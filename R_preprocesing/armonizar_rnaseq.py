#!/usr/bin/env python3
"""Armoniza estos siete CSV por identificadores; conserva los conteos crudos.

Uso: python armonizar_rnaseq.py --input-dir upload --output-dir resultados
Dependencias: Python >=3.10, pandas, numpy.
"""
import argparse
import csv
import hashlib
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

FILES = {
    "counts": "crudaCompleta.csv",
    "clinical_main": "ListaPacientes2912023-3 (4).csv",
    "clinical_extra": "listaPacientesVal (8).csv",
    "train": "genes_train.csv",
    "test": "genes_test.csv",
    "validation": "genes_val (2).csv",
    "train_labels": "label_train.csv",
}
RESPONSE = {"NR": 0, "PD": 0, "SD": 0, "R": 1, "PR": 1, "CR": 1}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def canonical(value):
    """Solo variantes observadas gned/gned. y ned/ned.; nunca fuzzy matching."""
    key = re.sub(r"^(?:gned|ned)[/.]", "", str(value).strip())
    require(re.fullmatch(r"(?:SRR|ERR|DRR|EGAR)\d+", key) is not None,
            f"Identificador no reconocido: {value!r}")
    return key


def read_text(path):
    return pd.read_csv(path, dtype=str, keep_default_na=False, encoding="utf-8-sig")


def unique(values, context):
    s = pd.Series(list(values), dtype=str)
    require(not s.duplicated().any(),
            f"Duplicados en {context}: {s[s.duplicated(False)].tolist()}")


def indexed_file(path):
    d = read_text(path)
    require(d.shape[1] == 2 and d.columns[1] == "0", f"Formato inesperado: {path.name}")
    d.columns = ["export_index", "value"]
    require(d.export_index.str.fullmatch(r"\d+").all(), f"Índice inválido: {path.name}")
    d.export_index = d.export_index.astype(int)
    unique(d.export_index, path.name)
    require(set(d.export_index) == set(range(len(d))), f"Índices discontinuos: {path.name}")
    return d.sort_values("export_index").reset_index(drop=True)


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def write_csv(d, path):
    d.to_csv(path, index=False, encoding="utf-8", lineterminator="\n")


def run(input_dir, output_dir):
    paths = {k: input_dir / v for k, v in FILES.items()}
    for p in paths.values():
        require(p.is_file(), f"Falta archivo: {p}")
    require(not output_dir.exists() or not any(output_dir.iterdir()),
            "La carpeta de salida debe estar vacía para no sobreescribir resultados.")

    with paths["counts"].open(encoding="utf-8-sig", newline="") as stream:
        header = next(csv.reader(stream))
    require(header[0] == "Geneid", "Se esperaba Geneid como primera columna.")
    raw_ids = header[1:]
    raw_keys = [canonical(x) for x in raw_ids]
    unique(raw_ids, "cabecera cruda")
    unique(raw_keys, "cabecera cruda normalizada")

    frames = []
    for key in ("clinical_main", "clinical_extra"):
        d = read_text(paths[key])
        require({"run_accession", "Base", "Best RECIST response"} <= set(d.columns),
                f"Faltan columnas clínicas: {paths[key].name}")
        require(set(d.columns) <= {"run_accession", "Base", "Best RECIST response", "Tipo"},
                "Hay nuevas variables clínicas: actualizar el script para conservarlas.")
        if "Tipo" not in d:
            d["Tipo"] = ""
        d["canonical_id"] = d.run_accession.map(canonical)
        d["clinical_source"] = paths[key].name
        frames.append(d)
    clinical = pd.concat(frames, ignore_index=True)
    unique(clinical.canonical_id, "archivos clínicos unidos")
    require(set(clinical.canonical_id) == set(raw_keys),
            "Muestras sin correspondencia entre conteos y datos clínicos: "
            + str(set(clinical.canonical_id) ^ set(raw_keys)))
    clinical_order_matches = clinical.canonical_id.tolist() == raw_keys
    clinical = clinical.set_index("canonical_id")
    response_clean = clinical["Best RECIST response"].str.strip().str.upper()
    require(response_clean.isin(RESPONSE).all(), "Respuesta clínica no reconocida.")
    require(clinical.Base.str.strip().ne("").all(), "Falta Base/autor.")
    clinical["response_binary"] = response_clean.map(RESPONSE).astype(int)

    split_frames = []
    for split in ("train", "test", "validation"):
        d = indexed_file(paths[split])
        d["canonical_id"] = d.value.map(canonical)
        d["historical_split"] = split
        d["split_source"] = paths[split].name
        unique(d.canonical_id, split)
        split_frames.append(d)
    splits = pd.concat(split_frames, ignore_index=True)
    unique(splits.canonical_id, "unión de particiones históricas")
    require(set(splits.canonical_id) <= set(raw_keys), "Particiones con muestras ajenas a conteos.")

    labels = indexed_file(paths["train_labels"])
    require(labels.value.isin(["0", "1"]).all(), "Labels distintos de 0/1.")
    training = split_frames[0].merge(labels, on="export_index", how="outer",
                                   suffixes=("_sample", "_label"), validate="one_to_one", indicator=True)
    require(training._merge.eq("both").all(), "Índices de labels y train no coinciden.")
    expected = training.canonical_id.map(clinical.response_binary)
    require(training.value_label.astype(int).eq(expected).all(),
            "Conflicto entre labels de entrenamiento y respuestas clínicas; revisar antes de continuar.")

    ordered = sorted(raw_keys)
    id_map = {key: f"RNA{i:04d}" for i, key in enumerate(ordered, 1)}
    c = clinical.loc[ordered]
    s = splits.set_index("canonical_id").reindex(ordered)
    bases = c.Base.str.strip()
    dataset_map = {label: f"DS{i:02d}" for i, label in enumerate(sorted(bases.unique()), 1)}
    tumor = c.Tipo.str.strip()
    tumor_map = {"lung": "Lung", "oral": "Oral", "thymic": "Thymic"}
    clinical_out = pd.DataFrame({
        "sample_id": [id_map[x] for x in ordered],
        "dataset_id": bases.map(dataset_map).to_numpy(),
        "author_dataset": bases.to_numpy(),
        "tumor_type": tumor.replace(tumor_map).to_numpy(),
        "tumor_type_status": np.where(tumor.eq(""), "missing_in_source", "reported"),
        "response_original": c["Best RECIST response"].to_numpy(),
        "response_category": c["Best RECIST response"].str.strip().str.upper().to_numpy(),
        "response_binary": c.response_binary.to_numpy(),
        "response_label": c.response_binary.map({0: "NR", 1: "R"}).to_numpy(),
        "historical_split": s.historical_split.fillna("unassigned").to_numpy(),
        "historical_order": (s.export_index + 1).astype("Int64").to_numpy(),
        "in_historical_split": s.historical_split.notna().astype(int).to_numpy(),
        "response_check": ["matches_label_train" if x in set(training.canonical_id)
                           else "clinical_only_no_label_file" for x in ordered],
        "clinical_source": c.clinical_source.to_numpy(),
    })
    raw_map = dict(zip(raw_keys, raw_ids))
    crosswalk = pd.DataFrame({
        "sample_id": [id_map[x] for x in ordered],
        "canonical_accession": ordered,
        "original_counts_id": [raw_map[x] for x in ordered],
        "original_clinical_id": c.run_accession.to_numpy(),
        "original_split_id": s.value.fillna("").to_numpy(),
        "split_source": s.split_source.fillna("").to_numpy(),
        "original_export_index": s.export_index.astype("Int64").to_numpy(),
    })

    counts = pd.read_csv(paths["counts"], index_col=0)
    unique(counts.index, "genes")
    require(not counts.index.isna().any() and (counts.index.astype(str).str.strip() != "").all(),
            "Identificadores de gen vacíos.")
    a = counts.to_numpy()
    require(np.issubdtype(a.dtype, np.number), "Conteos no numéricos.")
    require(np.isfinite(a).all() and (a >= 0).all() and (a % 1 == 0).all(),
            "Hay conteos ausentes, negativos o no enteros.")
    require((counts.sum(axis=0) > 0).all(), "Muestras sin conteos.")
    counts.columns = raw_keys
    normalized = counts.loc[:, ordered].copy()
    normalized.columns = [id_map[x] for x in ordered]
    normalized.index.name = "gene_id"

    unassigned = clinical_out[clinical_out.historical_split.eq("unassigned")]
    audit = {
        "samples": len(ordered), "genes": len(counts),
        "historical_split_counts": clinical_out.historical_split.value_counts().to_dict(),
        "responses": clinical_out.response_label.value_counts().to_dict(),
        "unassigned_samples": unassigned.sample_id.tolist(),
        "unassigned_accessions": [x for x in ordered if id_map[x] in set(unassigned.sample_id)],
        "tumor_type_missing": int(tumor.eq("").sum()),
        "author_dataset_groups": len(dataset_map),
        "clinical_concatenation_matches_original_counts_order": clinical_order_matches,
        "train_label_comparisons": len(training), "train_label_conflicts": 0,
        "cross_split_duplicates": 0, "duplicate_genes": 0,
        "zero_count_genes_retained": int((counts.sum(axis=1) == 0).sum()),
        "counts_unchanged": True,
        "new_random_split_created": False,
        "inputs_sha256": {p.name: sha256(p) for p in paths.values()},
        "software": {"pandas": pd.__version__, "numpy": np.__version__},
    }
    output_dir.mkdir(parents=True, exist_ok=True)
    write_csv(clinical_out, output_dir / "datos_clinicos_unificados.csv")
    write_csv(crosswalk, output_dir / "correspondencia_codigos.csv")
    # CSV comprimido: pandas/R pueden leerlo directamente; conserva todos los enteros.
    matrix_path = output_dir / "conteos_crudos_codigos_nuevos.csv.gz"
    normalized.to_csv(matrix_path, compression={"method": "gzip", "mtime": 0}, lineterminator="\n")
    # Verificación del archivo realmente escrito, valor por valor, tras reordenar por ID.
    reread = pd.read_csv(matrix_path, index_col=0)
    pd.testing.assert_frame_equal(reread, normalized, check_dtype=False)
    exported_c = read_text(output_dir / "datos_clinicos_unificados.csv")
    require(exported_c.sample_id.tolist() == reread.columns.tolist(),
            "El orden clínico no coincide con la matriz exportada.")
    audit["written_matrix_roundtrip_verified"] = True
    (output_dir / "auditoria.json").write_text(json.dumps(audit, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(audit, ensure_ascii=False, indent=2))
    return audit


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    run(args.input_dir, args.output_dir)
