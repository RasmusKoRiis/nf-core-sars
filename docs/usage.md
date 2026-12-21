# nf-core/sars: Usage

## Sample CSV versions

See [local tests and pre-merge checks](report_testing.md) for the CI commands and import checks.

The default is `--report_schema legacy`. Try `--report_schema both` in a fresh output directory to compare exports before changing an importer.

| Option   | Usual report directory | Extra directory `report_v2/` |
| -------- | ---------------------- | ---------------------------- |
| `legacy` | Original CSV           | None                         |
| `both`   | Original CSV           | V2 with the same filename    |
| `v2`     | V2 CSV                 | None                         |

The local `wrapper-sars-wgs-fixed.sh` accepts the same choices with `-S`. Use a revision that supports v2 when selecting `both` or `v2`.

FASTQ reports stay in `report/` and FASTA reports in `reportfasta/`. The option applies to the primary CSV and the copies with and without software versions.
The FASTQ `Sample` becomes `sample_id`. FASTA `Sample` is the supplied sequence name and becomes `fasta_sample_name`.
Use `--mode fasta` for those CSVs in the standalone commands below.

The SC2 database updater lives in `ngs_scripts/sarsseq/master_csv`. The routine wrappers in `ngs_scripts/sarsseq/` use the same LabWare share and directory as FluSeq. They read `NGS_PREP_SC2_report.csv` and update `SC2/master.csv`.
Install the matching importer before selecting `v2`. With `both`, the updater reads the original report once and ignores `report_v2/`.
Running Nextflow directly or using this repository's standalone wrapper leaves the SC2 master update to the routine wrappers.

The two coverage columns and the two mixed-site columns stay separate so the database and QC checks can retain disagreements.
Only `GISAID_Comment` and `GISAID_Kommentar` share a column. An empty cell can take the other value. Conflicting nonempty aliases stop conversion.
The S and ORF1a display columns are removed only after checking their contents against the complete lists. The adapter preserves the original semicolon or comma separators.
A legacy import restores the aliases and recreates display groups from those lists. It may add optional aliases and fill their blank cells.

See the [header mapping](report_schema_v2.md) or [filterable workbook](report_schema_v2.xlsx).
V2 uses lowercase English names with underscores. Counts end in `_count`, percentages in `_pct` and fractions in `_fraction`.
The adapter runs after the existing report is complete. It preserves the text it receives, including leading zeros, quoted commas, literal `NA`, empty cells and site-specific columns.
It cannot recover values already changed upstream. Input files and intermediate tables keep their existing formats.

To convert an existing CSV or make a compatibility copy for an older importer, choose new output filenames. The adapter refuses to overwrite files.

```bash
python3 bin/report_schema.py RUN.csv RUN.v2.csv --mode fastq
python3 bin/report_schema.py RUN.v2.csv RUN.compat.csv --mode fastq --to-legacy
```

Compare both versions in a test copy of each external importer before switching the primary export. Check that the same IDs and values survive either import order.

## Introduction

This repository currently exposes three workflow modes through the `--file` parameter:

- `fastq-workflow`: end-to-end Nanopore FASTQ processing with consensus generation, depth analysis, primer QC, Nextclade summaries, and reporting.
- `fasta-workflow`: FASTA-only analysis for Nextclade annotation and resistance reporting.
- `primercheck-workflow`: primer mismatch QC for consensus FASTA files.

## FASTQ workflow samplesheet

The FASTQ workflow expects a CSV samplesheet supplied with `--input`. The required columns are:

| Column       | Description                                                                         |
| ------------ | ----------------------------------------------------------------------------------- |
| `SequenceID` | Sample identifier used in reports and downstream outputs.                           |
| `Barcode`    | Barcode directory name used to find demultiplexed FASTQ files under `--samplesDir`. |
| `KonsCt`     | Optional Ct value retained in the metadata sheet.                                   |

Example:

```csv
SequenceID,Barcode,KonsCt
sample_001,barcode01,23.1
sample_002,barcode02,27.8
```

`--samplesDir` should contain demultiplexed barcode folders like:

```text
data/
├── barcode01/
│   ├── runA_pass_barcode01_000.fastq.gz
│   └── runA_pass_barcode01_001.fastq.gz
└── barcode02/
    └── runA_pass_barcode02_000.fastq.gz
```

## Running the FASTQ workflow

```bash
nextflow run . \
    -profile docker \
    --file fastq-workflow \
    --input assets/samplesheet.csv \
    --samplesDir ../data \
    --primerdir assets/primer_schemes/ncov-2019_midnight/v3.0.0 \
    --outdir results
```

Key parameters:

- `--primerdir`: directory containing the primer scheme resources used in the lab.
- `--primer_bed`: explicit BED file override for the primer scheme.
- `--reference`: explicit reference FASTA override.
- `--primer_fasta`: explicit primer FASTA override.
- `--runid`: run identifier shown in the generated reports.
- `--seq_instrument`: sequencing instrument label shown in reports.

## Running the FASTA workflow

Use the FASTA workflow when consensus sequences already exist and only downstream annotation and reporting are needed.

```bash
nextflow run . \
    -profile docker \
    --file fasta-workflow \
    --fasta "/path/to/*.fasta" \
    --runid RUN_001 \
    --outdir fasta-results
```

## Running the primercheck workflow

The primer-check workflow builds the primer database for a scheme and produces mismatch metrics for every sequence in the supplied FASTA file(s).

```bash
nextflow run . \
    -profile docker \
    --file primercheck-workflow \
    --fasta /path/to/consensus.fasta \
    --primer_bed /path/to/primer.scheme.bed \
    --primer_fasta /path/to/primers.fasta \
    --primer_set_name VM.3 \
    --runid VM3_Q1 \
    --outdir primercheck-results
```

## Profiles

The pipeline ships with the standard nf-core execution profiles, including `docker`, `singularity`, `apptainer`, `podman`, `conda`, `mamba`, `test`, and `test_full`.

## Running with parameter files

You can place pipeline parameters in a YAML or JSON file and pass them with `-params-file`:

```bash
nextflow run . -profile docker -params-file params.yaml
```

This is the preferred way to store reusable run settings. Avoid using `-c` for pipeline parameters; use it only for infrastructure-level Nextflow configuration.
