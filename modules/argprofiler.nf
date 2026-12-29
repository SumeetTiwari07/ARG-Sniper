#!/usr/bin/env nextflow

// ARGprofiler module: KMA alignment + high-confidence mapstat filtering
nextflow.enable.dsl=2

// Align reads to the ARGprofiler (PanRes) database
process kma_align {
    tag "${sample_name}"
    container "${params.container__kma}"
    publishDir "${params.OUTPUT}/kma", mode: 'copy', pattern: '*.{mapstat,kma.log}'

    input:
    tuple val(sample_name), path(R1_fastq), path(R2_fastq)

    output:
    tuple val(sample_name), path("${sample_name}.mapstat"), emit: mapstat
    path "${sample_name}.kma.log", emit: log

    script:
    """
    kma -ipe ${R1_fastq} ${R2_fastq} \\
        -o ${sample_name} \\
        -t_db ${params.argprofilerdb} \\
        -ef -1t1 -mrs ${params.kma_mrs} -nf \\
        -t ${task.cpus} \\
        2> ${sample_name}.kma.log
    """
}

// Filter mapstat for high-confidence ARG calls
process mapstat_filter {
    tag "${sample_name}"
    container  "${params.container__kma}"   // any image with R + optparse
    publishDir params.OUTPUT, mode: 'copy'

    input:
    tuple val(sample_name), path(mapstat)
    path refdata

    output:
    tuple val(sample_name), path("ARGprofiler_report_${sample_name}.txt"), emit: kma_report
    //tuple val(sample_name), path("${sample_name}.mapstat"), emit: all_calls

    script:
    """
    mapstatFilters.R \\
        -i ${mapstat} \\
        -o ARGprofiler_report_${sample_name}.txt \\
        -r ${refdata} \\
        -a ${sample_name}.mapstat.all \\
        ${params.mapstat_filter_args} \\
        -v
    """
}
