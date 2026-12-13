/*
 * Simulate, pre-filter, align, and live-scan one batch of pairs in memory.
 *
 * Instead of staging ~65 GB of FASTQs in and ~110 GB of BAMs out, `unimap
 * align-batch` generates reads directly from the reference FASTA for this
 * batch's regions, runs 3-stage MAPQ>=2 pre-filtering (when --prefilter true:
 * Stage A exact genome-wide concordant multi-copy tie filter in Julia, Stage B
 * deduplicated single-end L-mer bowtie2 pre-screen, Stage C paired-end bowtie2
 * `-f --interleaved - --no-mixed --no-discordant` on the remaining ambiguous
 * pairs), parses SAM records live off bowtie2 stdout, asserts exact pair counts
 * against `n_pairs` from `batches.tsv`, and writes a compact `.scan.gz` shard.
 */

process ALIGN_BATCH {
    tag   { "L=${L} batch ${batch}" }

    container params.container_unimap

    publishDir "${params.outdir}/alignment/logs", mode: params.publish_mode,
               pattern: "*.bowtie2.log"
    // Compact pre-scanned shards (~2-3 GB genome-wide); only needed to re-score.
    publishDir "${params.outdir}/alignment/shards", mode: params.publish_mode,
               pattern: "*.scan.gz",
               enabled: ((params.publish_shards as boolean) || (params.publish_bams as boolean))

    input:
    tuple val(L), val(batch), val(n_pairs)
    path meta,        stageAs: 'sim/*'
    path fasta
    path fai
    path index_files
    val  index_name
    val  aligner_args

    output:
    path "sim_L${L}_${batch}.scan.gz",     emit: shard
    path "sim_L${L}_${batch}.bowtie2.log", emit: log
    path "bowtie2_version.txt",            emit: version

    script:
    def project   = params.unimap_project ? "export UNIMAP_PROJECT='${file(params.unimap_project)}'" : ''
    def prefilter = (params.prefilter as boolean) ? '' : '--no-prefilter'
    def esc_args  = aligner_args.replace("'", "'\\''")
    def prefix    = "sim_L${L}_${batch}"
    """
    ${project}
    export UNIMAP_THREADS=${params.julia_threads ?: task.cpus}

    bowtie2 --version > bowtie2_version.txt

    run_unimap align-batch \\
        -s sim \\
        -L ${L} \\
        -b "${batch}" \\
        -x "${index_name}" \\
        -f "${fasta}" \\
        -t ${task.cpus} \\
        --aligner-args='${esc_args}' \\
        --frag-mapq ${params.frag_mapq} \\
        --tolerance ${params.tolerance} \\
        --expected-pairs ${n_pairs} \\
        ${prefilter} \\
        -o "${prefix}.scan.gz" \\
        --log "${prefix}.bowtie2.log"

    cat "${prefix}.bowtie2.log" >&2
    """

    stub:
    """
    touch "sim_L${L}_${batch}.scan.gz" "sim_L${L}_${batch}.bowtie2.log"
    echo "bowtie2 stub" > bowtie2_version.txt
    """
}
