include { REPORT_SCHEMA } from '../../modules/local/report_schema/main'
include { REPORT } from './fixture'
include { REPORT as REPORTFASTA } from './fixture'

workflow {
    if (params.file == 'fasta-workflow') {
        REPORTFASTA()
        reports = REPORTFASTA.out.report.mix(REPORTFASTA.out.report_with_versions, REPORTFASTA.out.report_without_versions)
    } else {
        REPORT()
        reports = REPORT.out.report.mix(REPORT.out.report_with_versions, REPORT.out.report_without_versions)
    }
    if (params.report_schema in ['both', 'v2']) {
        REPORT_SCHEMA(reports, file("$projectDir/../../bin/report_schema.py"), params.file == 'fasta-workflow' ? 'fasta' : 'fastq')
    }
}
