/*
 * Merge compact `.scan.gz` alignment shards and write Zarr tracks + Parquet summaries.
 *
 * Shards are loaded in parallel, deduplicated F <= L channels are broadcast from
 * their canonical shorter read length, and per-base counts (`n_simulated`,
 * `n_correct`, saturating UInt16 `n_ectopic`) are written in chunk-aligned slabs
 * compressed lock-free across threads with Zstd. When `--tar_zarr true`,
 * `unimap score --tar-zarr` streams chunks directly into `mappability.zarr.tar`
 * without creating ~450k unpacked chunk files on disk.
 *
 * Checks, in order:
 *   - every batch in `batches.tsv` has its `.scan.gz` shard
 *   - every shard was aligned by the same bowtie2 build
 *   - every region and simulated fragment across all read lengths was scored
 *     exactly once (`unimap score` + `bin/check_score.jl` against `score.toml`)
 */

process SCORE {
    tag   { "L=${params.read_lengths}" }

    container params.container_unimap

    publishDir "${params.outdir}/scores", mode: params.publish_mode,
               saveAs: { fn -> fn.tokenize('/').last() }

    input:
    path meta,     stageAs: 'sim/*'
    path manifest, stageAs: 'batches.tsv'
    path shards,   stageAs: 'sim/aln/*'
    path versions, stageAs: 'versions/bowtie2_version*.txt'
    path fasta
    path fai
    val  index_name
    val  aligner_args

    output:
    path "sim/scores/mappability.zarr${params.tar_zarr ? '.tar' : ''}", emit: zarr
    path "sim/scores/*.parquet",                                       emit: tables
    path "sim/scores/score.toml",                                      emit: toml
    path "sim/align.toml",                                             emit: align_toml

    script:
    def project   = params.unimap_project ? "export UNIMAP_PROJECT='${file(params.unimap_project)}'" : ''
    def toml_args = aligner_args.tokenize(' ').collect { '"' + it.replace('\\', '\\\\').replace('"', '\\"') + '"' }.join(', ')
    def tar_flag  = (params.tar_zarr as boolean) ? '--tar-zarr' : ''
    """
    ${project}
    export UNIMAP_THREADS=${params.julia_threads ?: task.cpus}

    echo "task dir: \${PWD}" >&2
    df -h . >&2 || true

    # ---- every planned shard is here --------------------------------------
    missing=0
    while IFS=\$'\\t' read -r L batch n_regions n_pairs; do
        if [ ! -s "sim/aln/sim_L\${L}_\${batch}.scan.gz" ]; then
            echo "error: no shard for L=\${L} batch \${batch} (\${n_pairs} pairs)" >&2
            missing=\$(( missing + 1 ))
        fi
    done < <(tail -n +2 batches.tsv)
    n_planned=\$(( \$(wc -l < batches.tsv) - 1 ))
    n_shards=\$(ls sim/aln/ | grep -c '\\.scan\\.gz\$' || true)
    if [ "\${missing}" -ne 0 ] || [ "\${n_shards}" -ne "\${n_planned}" ]; then
        echo "error: \${n_planned} batch(es) planned, \${n_shards} shard(s) received" >&2
        exit 1
    fi

    # ---- one bowtie2 build for all of them --------------------------------
    first=\$(ls versions/* | head -n 1)
    for v in versions/*; do
        if ! cmp -s "\${first}" "\${v}"; then
            echo "error: shards were aligned by different bowtie2 builds:" >&2
            cat versions/* | grep -i version | sort | uniq -c >&2
            exit 1
        fi
    done
    cp "\${first}" sim/aln/bowtie2_version.txt

    {
        printf '%s\\n' \\
            'aligner = "bowtie2"' \\
            'index = "${index_name}"' \\
            'aligner_args = [${toml_args.replace("'", "'\\''")}]' \\
            'bowtie2 = "bowtie2"' \\
            'prefilter = ${params.prefilter as boolean}' \\
            'dedup_channels = ${params.dedup_channels as boolean}' \\
            'nextflow_session = "${workflow.sessionId}"' \\
            'nextflow_run = "${workflow.runName}"' \\
            'pipeline = "${workflow.manifest.name} ${workflow.manifest.version}"' \\
            'pipeline_commit = "${workflow.commitId ?: ''}"'
        printf 'script = "ALIGN_BATCH: %s streaming scan shards"\\n' "\${n_planned}"
        printf 'created = "%s"\\n' "\$(date -u +%Y-%m-%dT%H:%M:%SZ)"
    } > sim/align.toml

    # ---- score (streams straight to .zarr.tar when --tar-zarr is set) -----
    run_unimap score \\
        -s sim \\
        -f "${fasta}" \\
        --cutoffs "${params.cutoffs}" \\
        --frag-mapq ${params.frag_mapq} \\
        --tolerance ${params.tolerance} \\
        ${tar_flag}

    check_score.jl sim/simulate.toml sim/scores/score.toml
    """

    stub:
    """
    mkdir -p sim/scores
    touch sim/scores/mappability.zarr${params.tar_zarr ? '.tar' : ''} sim/scores/misplacement_summary.parquet \\
          sim/scores/score.toml sim/align.toml
    """
}
