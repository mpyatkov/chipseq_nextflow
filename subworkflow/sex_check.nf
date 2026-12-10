workflow SEX_CHECK {
    take:
    all_bams
    labels
    sex_marker_genes
    chipseq_sex_markers     // SAF, or assets/NO_FILE to skip the ChIP-seq marker part
    norm_factors
    
    main:
    only_bam_files = all_bams
        .collect{it -> it[2]}

    COUNT_SEX_MARKERS(only_bam_files, sex_marker_genes, chipseq_sex_markers)

    GENERATE_REPORT(
        labels,
        norm_factors,
        COUNT_SEX_MARKERS.out.counts,
        COUNT_SEX_MARKERS.out.chip_counts
    )
    emit:
    report = GENERATE_REPORT.out
}

process COUNT_SEX_MARKERS {

    executor 'sge'
    cpus 16
    memory '32 GB'
    time '4h'

    container params.containers.subread
    // echo true
    
    input:
    path(bam_files)
    path(sex_marker_genes)
    path(chipseq_sex_markers)

    output:
    path("sex_markers.counts"), emit: counts
    path("chipseq_sex_markers.counts"), emit: chip_counts
    
    script:
    // ChIP-seq markers are counted in a separate run: their windows overlap the old Kdm5d/Eif2s3y
    // windows, and featureCounts would drop fragments overlapping two features of one SAF.
    // -B -C match the counting used to set the --chip_* thresholds of sex_check_atac.R.
    def chip_cmd = chipseq_sex_markers.name == 'NO_FILE'
        ? "touch chipseq_sex_markers.counts"
        : "featureCounts -F SAF -a $chipseq_sex_markers -p --countReadPairs -B -C -Q 30 -T $task.cpus -o chipseq_sex_markers.counts *.bam"
    """
    
    featureCounts -F SAF -a $sex_marker_genes -p --countReadPairs -Q 30 -T $task.cpus \
        -o sex_markers.counts *.bam

    $chip_cmd
    """
}


process GENERATE_REPORT {
    tag "${group_name}"
    cpus 1
    container params.rlang_sif
    executor 'local'
    // publishDir path: "${params.output_dir}/mumerge_output/", mode: "copy", pattern: "${group_name}_mumerge.bed", overwrite: true
    publishDir path: "${params.output_dir}/summary/", mode: "copy", pattern: "*.xlsx", overwrite: true
    
    input:
    path(labels)
    path(norm_factors)
    path(counts)
    path(chip_counts)       // empty file when the ChIP-seq markers were skipped

    output:
    path("*.xlsx")
    
    script:
    """
    sex_check_atac.R \
        --counts $counts \
        --chip_counts $chip_counts \
        --norm_factors $norm_factors \
        --samples $labels \
        --output_file sex_confirmation.xlsx \
        --warnings_file sex_check_warnings.txt
    """
}


