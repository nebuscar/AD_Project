#!/usr/bin/env python3
import csv
import gzip
import re
import sys
from pathlib import Path


CHARACTERISTIC_KEYS = {
    "tissue": "tissue",
    "genotype": "genotype_raw",
    "pathological diagnosis": "diagnosis_raw",
    "Sex": "Sex",
}

OUTPUT_FIELDS = [
    "orig.ident",
    "sample_title",
    "geo_accession",
    "source_name",
    "tissue",
    "genotype_raw",
    "APOE",
    "Diagnosis",
    "group",
    "Sex",
    "Age",
    "supplementary_file",
]


def clean_value(value):
    value = value.strip()
    if len(value) >= 2 and value[0] == '"' and value[-1] == '"':
        value = value[1:-1]
    return value


def parse_series_matrix(path):
    fields = {}
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("!series_matrix_table_begin"):
                break
            if not line.startswith("!Sample_"):
                continue
            parts = line.rstrip("\n").split("\t")
            key = parts[0]
            values = [clean_value(x) for x in parts[1:]]
            fields.setdefault(key, []).append(values)
    return fields


def require_sample_field(fields, key):
    if key not in fields or not fields[key]:
        raise KeyError(f"Missing required GEO sample field: {key}")
    return fields[key][0]


def optional_sample_field(fields, key, n_samples):
    if key not in fields or not fields[key]:
        return [""] * n_samples
    values = fields[key][0]
    if len(values) != n_samples:
        raise ValueError(f"Field {key} has {len(values)} values, expected {n_samples}")
    return values


def parse_characteristics(fields, n_samples):
    parsed = {out_key: [""] * n_samples for out_key in CHARACTERISTIC_KEYS.values()}
    for row in fields.get("!Sample_characteristics_ch1", []):
        if len(row) != n_samples:
            raise ValueError(
                "!Sample_characteristics_ch1 row has "
                f"{len(row)} values, expected {n_samples}"
            )
        first_key = row[0].split(":", 1)[0].strip() if ":" in row[0] else row[0].strip()
        if first_key not in CHARACTERISTIC_KEYS:
            continue
        out_key = CHARACTERISTIC_KEYS[first_key]
        parsed[out_key] = [
            value.split(":", 1)[1].strip() if ":" in value else value.strip()
            for value in row
        ]
    return parsed


def norm_genotype(value):
    genotype = value.strip().upper().replace(" ", "")
    if genotype == "E2/E3":
        return "APOE2"
    if genotype == "E3/E3":
        return "APOE3"
    if genotype in {"E3/E4", "E4/E4"}:
        return "APOE4"
    raise ValueError(f"Unexpected APOE genotype: {value}")


def norm_diagnosis(value):
    diagnosis = value.strip()
    if diagnosis.upper() == "AD":
        return "AD"
    if diagnosis.lower() == "control":
        return "Control"
    raise ValueError(f"Unexpected pathological diagnosis: {value}")


def sample_number(title):
    match = re.search(r"GEX_(\d+)R", title)
    return match.group(1) if match else title


def main():
    if len(sys.argv) != 3:
        raise SystemExit("usage: parse_gse237718_metadata.py SERIES_MATRIX OUT_CSV")

    matrix_path = Path(sys.argv[1])
    out_path = Path(sys.argv[2])
    fields = parse_series_matrix(matrix_path)

    titles = require_sample_field(fields, "!Sample_title")
    n_samples = len(titles)
    accessions = optional_sample_field(fields, "!Sample_geo_accession", n_samples)
    source_names = optional_sample_field(fields, "!Sample_source_name_ch1", n_samples)
    suppl = optional_sample_field(fields, "!Sample_supplementary_file_1", n_samples)
    characteristics = parse_characteristics(fields, n_samples)

    rows = []
    for i, title in enumerate(titles):
        orig_ident = "S" + sample_number(title)
        apoe_group = norm_genotype(characteristics["genotype_raw"][i])
        diagnosis = norm_diagnosis(characteristics["diagnosis_raw"][i])
        rows.append(
            {
                "orig.ident": orig_ident,
                "sample_title": title,
                "geo_accession": accessions[i],
                "source_name": source_names[i],
                "tissue": characteristics["tissue"][i],
                "genotype_raw": characteristics["genotype_raw"][i],
                "APOE": apoe_group,
                "Diagnosis": diagnosis,
                "group": f"{diagnosis}_{apoe_group}",
                "Sex": characteristics["Sex"][i],
                "Age": "",
                "supplementary_file": suppl[i].replace("ftp://", "https://"),
            }
        )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=OUTPUT_FIELDS)
        writer.writeheader()
        writer.writerows(rows)

    summary = {}
    for row in rows:
        summary[row["group"]] = summary.get(row["group"], 0) + 1
    for key in sorted(summary):
        print(f"{key}\t{summary[key]}")


if __name__ == "__main__":
    main()
