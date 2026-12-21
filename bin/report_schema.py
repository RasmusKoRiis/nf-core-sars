#!/usr/bin/env python3
"""Translate completed sample reports without inferring types or changing units."""

import argparse
import csv
from pathlib import Path

IDENTITIES = {"fastq": "sample_id", "fasta": "fasta_sample_name"}
SHARED = {
    "RunID": "run_id",
    "Instrument ID": "sequencing_instrument_id",
    "Date": "report_generated_date",
    "Release Version": "method_release_label",
    "Barcode": "barcode_id",
    "PCR-PlatePosition": "pcr_plate_well",
    "KonsCt": "kons_ct",
    "Pool": "sequencing_pool_id",
    "clade": "nextclade_clade",
    "coverage": "nextclade_genome_coverage_fraction",
    "qc.mixedSites.totalMixedSites": "nextclade_genome_mixed_site_count",
}
GENES = "E M N ORF1a ORF1b ORF3a ORF6 ORF7a ORF7b ORF8 ORF9b S".split()
PROJECT = {
    "Primer": "primer_scheme",
    "Nextclade_pango": "nextclade_pango_lineage",
    "partiallyAliased": "nextclade_partially_aliased_lineage",
    "clade_nextstrain": "nextclade_nextstrain_clade",
    "clade_who": "nextclade_who_clade",
    "NC_Genome_MixedSites": "nextclade_reported_mixed_site_count",
    "NC_Genome_QC": "nextclade_genome_qc_status",
    "NC_Genome_frameShifts": "nextclade_genome_frameshifts",
    "coverage_stats": "nextclade_stats_genome_coverage_fraction",
    "cdsCoverage": "nextclade_cds_coverage_fractions",
    "QC_overall_pct": "qc_genome_coverage_pct",
    "QC_cds_S": "qc_s_coverage_fraction",
    "QC_cds_ORF1a": "qc_orf1a_coverage_fraction",
    "QC_cds_ORF1b": "qc_orf1b_coverage_fraction",
    "QC": "qc_notes",
    "NGS_QC_Sum": "genome_qc_flags",
    "GISAID_Comment": "gisaid_review_flag",
    "GISAID_Kommentar": "gisaid_review_flag",
    "NGS_Script_vers": "software_versions",
    "Spike_mAbs_inhibitors": "spike_mabs_reported_mutations",
    "3CLpro_inhibitors": "antiviral_3clpro_reported_mutations",
    "RdRp_inhibitors": "antiviral_rdrp_reported_mutations",
    "Spike_Fold": "spike_max_fold_change",
    "3CLpro_Fold": "antiviral_3clpro_max_fold_change",
    "RdRp_Fold": "antiviral_rdrp_max_fold_change",
    "DR_Res_Paxlovid": "antiviral_paxlovid_reporting_code",
    "DR_Res_Remdesevir": "antiviral_remdesivir_reporting_code",
    "DR_Res_mAbs": "mabs_reporting_code",
}


def mapping(mode):
    names = {"Sample": IDENTITIES[mode], **SHARED, **PROJECT}
    for gene in GENES:
        for old, new in (("Substitutions", "substitutions"), ("Deletions", "deletions"), ("Insertions", "insertions")):
            names[f"{gene}_aa{old}"] = f"nextclade_{gene.lower()}_aa_{new}"
    return names


def check_headers(fields):
    normalized = [field.strip().casefold() for field in fields]
    if not normalized or "" in normalized or len(set(normalized)) != len(fields):
        raise ValueError("Empty, duplicate or colliding report headers")


def read_table(source):
    with Path(source).open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, strict=True)
        headers = reader.fieldnames or []
        check_headers(headers)
        rows = list(reader)
    for n, row in enumerate(rows, 2):
        if None in row or None in row.values():
            raise ValueError(f"Wrong number of cells on row {n}")
    return headers, rows


def check_ids(headers, rows, key):
    if key not in headers or any(k in headers for k in ("Sample", *IDENTITIES.values()) if k != key):
        raise ValueError(f"Expected {key} as the only sample identifier")
    seen = set()
    for n, row in enumerate(rows, 2):
        value = row[key].strip()
        if not value or value in seen:
            raise ValueError(f"Blank or duplicate {key} on row {n}")
        seen.add(value)


# Display fragments use the same 22-entry groups as the existing report.
LISTS = ("S_aaSubstitutions", "ORF1a_aaSubstitutions")
PARTS = {f"{field}_{i}": field for field in LISTS for i in range(1, 5)}


def chunks(value):
    # The final report writer replaces embedded commas with semicolons.
    delimiter = ";" if ";" in value else ","
    items = value.split(delimiter)
    groups = [delimiter.join(items[i : i + 22]) or "NA" for i in (0, 22, 44)]
    return groups + [delimiter.join(items[66:]) or "NA"]


def check_parts(row, n):
    for field in LISTS:
        if field not in row:
            continue
        for i, expected in enumerate(chunks(row[field]), 1):
            key = f"{field}_{i}"
            if row.get(key, "") not in ("", "NA", expected):
                raise ValueError(f"{key} disagrees with {field} on row {n}")


def restore_parts(row):
    for field in LISTS:
        if field in row:
            for i, value in enumerate(chunks(row[field]), 1):
                row[f"{field}_{i}"] = value


def export_table(table, mode):
    """Only named aliases can share an output header. Unknown site columns pass through."""
    headers, rows = table
    check_headers(headers)
    check_ids(headers, rows, "Sample")
    names = mapping(mode)
    reserved = set(names.values())
    groups = {}
    for column in headers:
        if column in PARTS:
            if PARTS[column] not in headers:
                raise ValueError(f"Missing complete list for {column}")
            continue
        if column in reserved:
            raise ValueError(f"Legacy column collides with v2 header {column}")
        groups.setdefault(names.get(column, column), []).append(column)
    check_headers(groups)
    output = []
    for n, row in enumerate(rows, 2):
        check_parts(row, n)
        result = {}
        for target, columns in groups.items():
            values = {row[column] for column in columns if row[column] != ""}
            if len(values) > 1:
                raise ValueError(f"Conflicting values for {target} on row {n}")
            result[target] = next(iter(values), "")
        output.append(result)
    return list(groups), output


def legacy_table(table, mode):
    """Expand the conventional legacy aliases for consumers of either CSV version."""
    headers, rows = table
    check_headers(headers)
    names = mapping(mode)
    if "Sample" in headers:
        check_ids(headers, rows, "Sample")
        if set(headers).intersection(names.values()):
            raise ValueError("Mixed legacy and v2 headers")
        return table
    check_ids(headers, rows, IDENTITIES[mode])
    reverse = {}
    for old, new in names.items():
        reverse.setdefault(new, []).append(old)
    fields = []
    for header in headers:
        if header in names or header in PARTS:
            raise ValueError(f"Mixed legacy and v2 headers at {header}")
        fields.extend(reverse.get(header, [header]))
    fields.extend(part for part, parent in PARTS.items() if parent in fields)
    check_headers(fields)
    output = []
    for row in rows:
        converted = {field: row[names.get(field, field)] for field in fields if field not in PARTS}
        restore_parts(converted)
        output.append(converted)
    return fields, output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--mode", required=True, choices=IDENTITIES)
    parser.add_argument("--to-legacy", action="store_true", help="Expand v2 headers for legacy imports")
    args = parser.parse_args()
    try:
        translate = legacy_table if args.to_legacy else export_table
        headers, rows = translate(read_table(args.source), args.mode)
        with args.output.open("x", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=headers, lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    except (OSError, ValueError, csv.Error) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
