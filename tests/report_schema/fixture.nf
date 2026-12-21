// Only the report producer is synthetic. Exercise the shipping adapter and publish rules.
process REPORT {
    output:
    path 'RUN.csv', emit: report
    path 'RUN_with_software_versions.csv', emit: report_with_versions
    path 'RUN_without_software_versions.csv', emit: report_without_versions

    script:
    """
    cat > RUN.csv <<'CSV'
    Sample,RunID,Instrument ID,Date,Release Version,Site note
    00068,001,Device,2026-01-02,dev,"a,b"
    CSV
    cp RUN.csv RUN_without_software_versions.csv
    sed '1s/\$/,NGS_Script_vers/;2s/\$/,fixture/' RUN.csv > RUN_with_software_versions.csv
    """
}
