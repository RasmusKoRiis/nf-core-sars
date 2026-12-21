import csv
import json
import re
import subprocess
import sys
from pathlib import Path

import pytest
from openpyxl import load_workbook

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
import report_schema as schema

sys.path.insert(0, str(ROOT / "scripts"))
import report_schema_dictionary as dictionary


def test_parameter_contract():
    definition = json.loads((ROOT / "nextflow_schema.json").read_text())
    options = definition.get("$defs", definition.get("definitions"))["input_output_options"]
    option = options["properties"]["report_schema"]
    assert option["default"] == "legacy"
    assert set(option["enum"]) == {"legacy", "both", "v2"}
    assert re.search(r"report_schema\s+= 'legacy'", (ROOT / "nextflow.config").read_text())


@pytest.mark.parametrize("mode", schema.IDENTITIES)
def test_csv_round_trip_with_unknown_columns_and_repeated_imports(tmp_path, mode):
    source = tmp_path / "before.csv"
    target = tmp_path / "after.csv"
    restored = tmp_path / "legacy.csv"
    with source.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["Sample", "RunID", "Instrument ID", "Date", "Release Version", "coverage", "Site note"])
        writer.writerow(["00068", "002", "A", "2026-01-01", "NA", "0.9500", 'quoted, "line"\nnext'])
        writer.writerow(["68", "002", "B", "", "v1", "0", ""])
    command = [sys.executable, ROOT / "bin/report_schema.py", "--mode", mode]
    subprocess.run([*command, source, target], check=True)
    subprocess.run([*command, target, restored, "--to-legacy"], check=True)
    old = schema.read_table(source)
    new = schema.read_table(target)
    assert new[0] == [
        schema.IDENTITIES[mode],
        "run_id",
        "sequencing_instrument_id",
        "report_generated_date",
        "method_release_label",
        "nextclade_genome_coverage_fraction",
        "Site note",
    ]
    assert [list(row.values()) for row in new[1]] == [list(row.values()) for row in old[1]]
    # A keyed consumer sees the same two logical rows in either import order.
    for order in ((old, new), (new, old)):
        master = {}
        writes = 0
        for table in order:
            for row in schema.legacy_table(table, mode)[1]:
                record = {key: row[key] for key in old[0]}
                if master.get(row["Sample"]) != record:
                    master[row["Sample"]] = record
                    writes += 1
        assert master == {row["Sample"]: row for row in old[1]}
        assert writes == 2
    assert schema.export_table(schema.read_table(restored), mode) == new
    before = target.read_bytes()
    assert subprocess.run([*command, source, target]).returncode != 0
    assert target.read_bytes() == before


@pytest.mark.parametrize(
    "text",
    [
        "",
        "Sample,,other\n",
        "Sample,sample\n",
        "Sample, RunID ,runid\n",
        "Sample,run_id\nx,1\n",
        "Sample,RunID,RUN_ID\nx,1,2\n",
        "Sample,sample_id\na,b\n",
        "Sample\na\na\n",
        "Sample,RunID\n,1\n",
        "Sample,RunID\na\n",
        "Sample\na,b\n",
    ],
)
def test_reject_malformed_or_ambiguous_csv(tmp_path, text):
    src = tmp_path / "in.csv"
    src.write_text(text)
    with pytest.raises(ValueError):
        schema.export_table(schema.read_table(src), "fastq")


def test_all_headers_and_documentation():
    rows = list(dictionary.rows())
    for mode in schema.IDENTITIES:
        names = schema.mapping(mode)
        assert all(re.fullmatch("[a-z][a-z0-9_]*", name) for name in names.values())
        assert set(names.items()) <= {(row[0], row[1]) for row in rows}
        values = {k: str(i) for i, k in enumerate(dict.fromkeys(names.values()))}
        row = {old: values[new] for old, new in names.items()}
        table = schema.export_table((list(row), [row]), mode)
        assert table[1] == [values]
        assert schema.export_table(schema.legacy_table(table, mode), mode) == table
    doc = (ROOT / "docs/report_schema_v2.md").read_text()
    assert doc == dictionary.markdown(rows)
    workbook = load_workbook(ROOT / "docs/report_schema_v2.xlsx", read_only=True)
    assert list(workbook.active.values) == [dictionary.HEADINGS, *rows]
    workbook.close()


@pytest.mark.parametrize("delimiter", [",", ";"])
def test_complete_lists_and_aliases(delimiter):
    items = [f"item{i}" for i in range(75)]
    row = {
        "Sample": "sequence name",
        "S_aaSubstitutions": delimiter.join(items),
        "S_aaSubstitutions_1": delimiter.join(items[:22]),
        "S_aaSubstitutions_4": delimiter.join(items[66:]),
        "NC_Genome_MixedSites": "2",
        "qc.mixedSites.totalMixedSites": "0",
        "GISAID_Comment": "",
        "GISAID_Kommentar": "Review",
        "coverage": "0.9500",
        "QC_overall_pct": "95",
        "coverage_stats": "0.96",
    }
    fields, [result] = schema.export_table((list(row), [row]), "fasta")
    assert result == {
        "fasta_sample_name": "sequence name",
        "nextclade_s_aa_substitutions": delimiter.join(items),
        "nextclade_reported_mixed_site_count": "2",
        "nextclade_genome_mixed_site_count": "0",
        "gisaid_review_flag": "Review",
        "nextclade_genome_coverage_fraction": "0.9500",
        "qc_genome_coverage_pct": "95",
        "nextclade_stats_genome_coverage_fraction": "0.96",
    }
    restored = schema.legacy_table((fields, [result]), "fasta")[1][0]
    for key in ("coverage", "coverage_stats", "NC_Genome_MixedSites", "qc.mixedSites.totalMixedSites"):
        assert restored[key] == row[key]
    assert restored["S_aaSubstitutions_4"] == row["S_aaSubstitutions_4"]
    assert restored["GISAID_Kommentar"] == restored["GISAID_Comment"] == "Review"


@pytest.mark.parametrize(
    "extra",
    [
        {"GISAID_Kommentar": "Review", "GISAID_Comment": "NA"},
        {"S_aaSubstitutions_1": "extra"},
        {"ORF1a_aaSubstitutions": "first", "ORF1a_aaSubstitutions_2": "second"},
    ],
)
def test_refuse_lossy_conversion(extra):
    row = {"Sample": "x", **extra}
    with pytest.raises(ValueError):
        schema.export_table((list(row), [row]), "fastq")


def test_reject_mixed_import():
    for fields in (["Sample", "run_id"], ["sample_id", "RunID"]):
        with pytest.raises(ValueError):
            schema.legacy_table((fields, []), "fastq")
