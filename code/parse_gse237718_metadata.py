#!/usr/bin/env python3
import csv
import gzip
import re
import sys
from pathlib import Path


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


def norm_genotype(value):
    value = value.replace("genotype:", "").strip()
    if "E2" in value:
        return "APOE2"
    if "E4" in value:
        return "APOE4"
    return "APOE3"


def norm_diagnosis(value):
    value = value.replace("pathological diagnosis:", "").strip()
    return "AD" if value.upper() == "AD" else "Control"


def norm_sex(value):
    return value.replace("Sex:", "").strip()


def sample_number(title):
    match = re.search(r"GEX_(\d+)R", title)
    return match.group(1) if match else title


def main():
    if len(sys.argv) != 3:
        raise SystemExit("usage: parse_gse237718_metadata.py SERIES_MATRIX OUT_CSV")
    matrix_path = Path(sys.argv[1])
    out_path = Path(sys.argv[2])
    fields = parse_series_matrix(matrix_path)

    titles = fields["!Sample_title"][0]
    accessions = fields["!Sample_geo_accession"][0]
    characteristics = fields["!Sample_characteristics_ch1"]
    suppl = fields.get("!Sample_supplementary_file_1", [[""] * len(titles)])[0]

    genotype_row = next(row for row in characteristics if row and row[0].startswith("genotype:"))
    diagnosis_row = next(row for row in characteristics if row and row[0].startswith("pathological diagnosis:"))
    sex_row = next(row for row in characteristics if row and row[0].startswith("Sex:"))

    rows = []
    for title, acc, genotype, diagnosis, sex, url in zip(
        titles, accessions, genotype_row, diagnosis_row, sex_row, suppl
    ):
        orig_ident = "S" + sample_number(title)
        apoe_group = norm_genotype(genotype)
        dx = norm_diagnosis(diagnosis)
        rows.append(
            {
                "orig.ident": orig_ident,
                "sample_title": title,
                "geo_accession": acc,
                "genotype_raw": genotype.replace("genotype:", "").strip(),
                "APOE": apoe_group,
                "Diagnosis": dx,
                "group": f"{dx}_{apoe_group}",
                "Sex": norm_sex(sex),
                "supplementary_file": url.replace("ftp://", "https://"),
            }
        )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    summary = {}
    for row in rows:
        summary[row["group"]] = summary.get(row["group"], 0) + 1
    for key in sorted(summary):
        print(f"{key}\t{summary[key]}")


if __name__ == "__main__":
    main()
