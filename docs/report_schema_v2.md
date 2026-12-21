# Sample CSV header mapping

Generated from [the adapter](../bin/report_schema.py) by `python3 scripts/report_schema_dictionary.py`. See [report options](usage.md#sample-csv-versions) and the [Excel workbook](report_schema_v2.xlsx).

The table includes optional fields. Only source columns present in the report are exported. Unknown site columns keep their original names. Units describe the source values and remain unchanged.

| Legacy header                   | V2 header                                  | Unit or format           | Handling           |
| ------------------------------- | ------------------------------------------ | ------------------------ | ------------------ |
| `Sample`                        | `sample_id`                                | Text                     | FASTQ only         |
| `Sample`                        | `fasta_sample_name`                        | Text                     | FASTA only         |
| `RunID`                         | `run_id`                                   | Text as supplied         | Rename             |
| `Instrument ID`                 | `sequencing_instrument_id`                 | Text as supplied         | Rename             |
| `Date`                          | `report_generated_date`                    | YYYY-MM-DD               | Rename             |
| `Release Version`               | `method_release_label`                     | Text as supplied         | Rename             |
| `Barcode`                       | `barcode_id`                               | Text as supplied         | Rename             |
| `PCR-PlatePosition`             | `pcr_plate_well`                           | Text as supplied         | Rename             |
| `KonsCt`                        | `kons_ct`                                  | Text as supplied         | Rename             |
| `Pool`                          | `sequencing_pool_id`                       | Text as supplied         | Rename             |
| `clade`                         | `nextclade_clade`                          | Text as supplied         | Rename             |
| `coverage`                      | `nextclade_genome_coverage_fraction`       | Fraction (0–1)           | Rename             |
| `qc.mixedSites.totalMixedSites` | `nextclade_genome_mixed_site_count`        | Count                    | Rename             |
| `Primer`                        | `primer_scheme`                            | Text as supplied         | Rename             |
| `Nextclade_pango`               | `nextclade_pango_lineage`                  | Text as supplied         | Rename             |
| `partiallyAliased`              | `nextclade_partially_aliased_lineage`      | Text as supplied         | Rename             |
| `clade_nextstrain`              | `nextclade_nextstrain_clade`               | Text as supplied         | Rename             |
| `clade_who`                     | `nextclade_who_clade`                      | Text as supplied         | Rename             |
| `NC_Genome_MixedSites`          | `nextclade_reported_mixed_site_count`      | Count                    | Rename             |
| `NC_Genome_QC`                  | `nextclade_genome_qc_status`               | Text as supplied         | Rename             |
| `NC_Genome_frameShifts`         | `nextclade_genome_frameshifts`             | Text as supplied         | Rename             |
| `coverage_stats`                | `nextclade_stats_genome_coverage_fraction` | Fraction (0–1)           | Rename             |
| `cdsCoverage`                   | `nextclade_cds_coverage_fractions`         | Gene and fraction pairs  | Rename             |
| `QC_overall_pct`                | `qc_genome_coverage_pct`                   | Percent (0–100)          | Rename             |
| `QC_cds_S`                      | `qc_s_coverage_fraction`                   | Fraction (0–1)           | Rename             |
| `QC_cds_ORF1a`                  | `qc_orf1a_coverage_fraction`               | Fraction (0–1)           | Rename             |
| `QC_cds_ORF1b`                  | `qc_orf1b_coverage_fraction`               | Fraction (0–1)           | Rename             |
| `QC`                            | `qc_notes`                                 | Text as supplied         | Rename             |
| `NGS_QC_Sum`                    | `genome_qc_flags`                          | Text as supplied         | Rename             |
| `GISAID_Comment`                | `gisaid_review_flag`                       | Text as supplied         | Merge aliases      |
| `GISAID_Kommentar`              | `gisaid_review_flag`                       | Text as supplied         | Merge aliases      |
| `NGS_Script_vers`               | `software_versions`                        | Semicolon-separated list | Rename             |
| `Spike_mAbs_inhibitors`         | `spike_mabs_reported_mutations`            | Semicolon-separated list | Rename             |
| `3CLpro_inhibitors`             | `antiviral_3clpro_reported_mutations`      | Comma-separated list     | Rename             |
| `RdRp_inhibitors`               | `antiviral_rdrp_reported_mutations`        | Comma-separated list     | Rename             |
| `Spike_Fold`                    | `spike_max_fold_change`                    | Fold change              | Rename             |
| `3CLpro_Fold`                   | `antiviral_3clpro_max_fold_change`         | Fold change              | Rename             |
| `RdRp_Fold`                     | `antiviral_rdrp_max_fold_change`           | Fold change              | Rename             |
| `DR_Res_Paxlovid`               | `antiviral_paxlovid_reporting_code`        | Text as supplied         | Rename             |
| `DR_Res_Remdesevir`             | `antiviral_remdesivir_reporting_code`      | Text as supplied         | Rename             |
| `DR_Res_mAbs`                   | `mabs_reporting_code`                      | Text as supplied         | Rename             |
| `E_aaSubstitutions`             | `nextclade_e_aa_substitutions`             | Semicolon or comma list  | Rename             |
| `E_aaDeletions`                 | `nextclade_e_aa_deletions`                 | Semicolon or comma list  | Rename             |
| `E_aaInsertions`                | `nextclade_e_aa_insertions`                | Semicolon or comma list  | Rename             |
| `M_aaSubstitutions`             | `nextclade_m_aa_substitutions`             | Semicolon or comma list  | Rename             |
| `M_aaDeletions`                 | `nextclade_m_aa_deletions`                 | Semicolon or comma list  | Rename             |
| `M_aaInsertions`                | `nextclade_m_aa_insertions`                | Semicolon or comma list  | Rename             |
| `N_aaSubstitutions`             | `nextclade_n_aa_substitutions`             | Semicolon or comma list  | Rename             |
| `N_aaDeletions`                 | `nextclade_n_aa_deletions`                 | Semicolon or comma list  | Rename             |
| `N_aaInsertions`                | `nextclade_n_aa_insertions`                | Semicolon or comma list  | Rename             |
| `ORF1a_aaSubstitutions`         | `nextclade_orf1a_aa_substitutions`         | Semicolon or comma list  | Rename             |
| `ORF1a_aaSubstitutions_1`       | `nextclade_orf1a_aa_substitutions`         | Semicolon or comma list  | Check display part |
| `ORF1a_aaSubstitutions_2`       | `nextclade_orf1a_aa_substitutions`         | Semicolon or comma list  | Check display part |
| `ORF1a_aaSubstitutions_3`       | `nextclade_orf1a_aa_substitutions`         | Semicolon or comma list  | Check display part |
| `ORF1a_aaSubstitutions_4`       | `nextclade_orf1a_aa_substitutions`         | Semicolon or comma list  | Check display part |
| `ORF1a_aaDeletions`             | `nextclade_orf1a_aa_deletions`             | Semicolon or comma list  | Rename             |
| `ORF1a_aaInsertions`            | `nextclade_orf1a_aa_insertions`            | Semicolon or comma list  | Rename             |
| `ORF1b_aaSubstitutions`         | `nextclade_orf1b_aa_substitutions`         | Semicolon or comma list  | Rename             |
| `ORF1b_aaDeletions`             | `nextclade_orf1b_aa_deletions`             | Semicolon or comma list  | Rename             |
| `ORF1b_aaInsertions`            | `nextclade_orf1b_aa_insertions`            | Semicolon or comma list  | Rename             |
| `ORF3a_aaSubstitutions`         | `nextclade_orf3a_aa_substitutions`         | Semicolon or comma list  | Rename             |
| `ORF3a_aaDeletions`             | `nextclade_orf3a_aa_deletions`             | Semicolon or comma list  | Rename             |
| `ORF3a_aaInsertions`            | `nextclade_orf3a_aa_insertions`            | Semicolon or comma list  | Rename             |
| `ORF6_aaSubstitutions`          | `nextclade_orf6_aa_substitutions`          | Semicolon or comma list  | Rename             |
| `ORF6_aaDeletions`              | `nextclade_orf6_aa_deletions`              | Semicolon or comma list  | Rename             |
| `ORF6_aaInsertions`             | `nextclade_orf6_aa_insertions`             | Semicolon or comma list  | Rename             |
| `ORF7a_aaSubstitutions`         | `nextclade_orf7a_aa_substitutions`         | Semicolon or comma list  | Rename             |
| `ORF7a_aaDeletions`             | `nextclade_orf7a_aa_deletions`             | Semicolon or comma list  | Rename             |
| `ORF7a_aaInsertions`            | `nextclade_orf7a_aa_insertions`            | Semicolon or comma list  | Rename             |
| `ORF7b_aaSubstitutions`         | `nextclade_orf7b_aa_substitutions`         | Semicolon or comma list  | Rename             |
| `ORF7b_aaDeletions`             | `nextclade_orf7b_aa_deletions`             | Semicolon or comma list  | Rename             |
| `ORF7b_aaInsertions`            | `nextclade_orf7b_aa_insertions`            | Semicolon or comma list  | Rename             |
| `ORF8_aaSubstitutions`          | `nextclade_orf8_aa_substitutions`          | Semicolon or comma list  | Rename             |
| `ORF8_aaDeletions`              | `nextclade_orf8_aa_deletions`              | Semicolon or comma list  | Rename             |
| `ORF8_aaInsertions`             | `nextclade_orf8_aa_insertions`             | Semicolon or comma list  | Rename             |
| `ORF9b_aaSubstitutions`         | `nextclade_orf9b_aa_substitutions`         | Semicolon or comma list  | Rename             |
| `ORF9b_aaDeletions`             | `nextclade_orf9b_aa_deletions`             | Semicolon or comma list  | Rename             |
| `ORF9b_aaInsertions`            | `nextclade_orf9b_aa_insertions`            | Semicolon or comma list  | Rename             |
| `S_aaSubstitutions`             | `nextclade_s_aa_substitutions`             | Semicolon or comma list  | Rename             |
| `S_aaSubstitutions_1`           | `nextclade_s_aa_substitutions`             | Semicolon or comma list  | Check display part |
| `S_aaSubstitutions_2`           | `nextclade_s_aa_substitutions`             | Semicolon or comma list  | Check display part |
| `S_aaSubstitutions_3`           | `nextclade_s_aa_substitutions`             | Semicolon or comma list  | Check display part |
| `S_aaSubstitutions_4`           | `nextclade_s_aa_substitutions`             | Semicolon or comma list  | Check display part |
| `S_aaDeletions`                 | `nextclade_s_aa_deletions`                 | Semicolon or comma list  | Rename             |
| `S_aaInsertions`                | `nextclade_s_aa_insertions`                | Semicolon or comma list  | Rename             |
