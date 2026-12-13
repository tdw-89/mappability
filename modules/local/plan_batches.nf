/*
 * Plan simulation regions and pack them into balanced alignment batches without
 * writing intermediate FASTQ files.
 *
 * `unimap plan` merges nearby loci (gap <= max F - 2) into simulation regions,
 * counts N-skipped starts in O(1) per fragment via non-ACGT prefix sums,
 * deduplicates identical F <= L channels across read lengths, and packs regions
 * greedy longest-first into balanced batches (`batch_plan.tsv`, `batches.tsv`).
 *
 * No FASTQ files are written here (~5 MB of TSV/TOML metadata instead of 49k
 * region FASTQs / ~65 GB of batched FASTQs), so alignment tasks launch within
 * seconds instead of waiting ~20 minutes on serial simulation and I/O.
 */

process PLAN_BATCHES {
    tag   { "L=${params.read_lengths}" }

    container params.container_unimap

    publishDir "${params.outdir}/simulation", mode: params.publish_mode,
               saveAs: { fn -> fn.startsWith('sim_meta/') ? fn - 'sim_meta/' : null }

    input:
    path fasta
    path fai
    path loci

    output:
    path "sim_meta/*",           emit: meta
    path "sim_meta/batches.tsv", emit: manifest

    script:
    def project = params.unimap_project ? "export UNIMAP_PROJECT='${file(params.unimap_project)}'" : ''
    def nb_arg  = params.n_batches ? "--n-batches ${params.n_batches}" : "--pairs-per-batch ${params.pairs_per_batch}"
    def dedup   = (params.dedup_channels as boolean) ? '' : '--no-dedup'
    """
    ${project}
    export UNIMAP_THREADS=${params.julia_threads ?: task.cpus}

    run_unimap plan \\
        -f "${fasta}" \\
        -l "${loci}" \\
        -o sim_meta \\
        -L "${params.read_lengths}" \\
        -F "${params.fragment_lengths}" \\
        --step ${params.step} \\
        --orientation ${params.orientation} \\
        ${nb_arg} \\
        ${dedup}

    n_regions=\$(( \$(wc -l < sim_meta/regions.tsv) - 1 ))
    n_planned_reg=\$(( \$(wc -l < sim_meta/batch_plan.tsv) - 1 ))
    if [ "\${n_regions}" -le 0 ] || [ "\${n_planned_reg}" -ne "\${n_regions}" ]; then
        echo "error: planned \${n_planned_reg} region(s) for \${n_regions} simulation region(s)" >&2
        exit 1
    fi
    n_tasks=\$(( \$(wc -l < sim_meta/batches.tsv) - 1 ))
    if [ "\${n_tasks}" -le 0 ]; then
        echo "error: batches.tsv contains no alignment batches" >&2
        exit 1
    fi
    """

    stub:
    def Ls = params.read_lengths.toString().tokenize(',').collect { it.trim() }.join(' ')
    """
    mkdir -p sim_meta
    touch sim_meta/simulate.toml sim_meta/loci.tsv sim_meta/loci.bed sim_meta/regions.tsv \\
          sim_meta/tiling.tsv sim_meta/batch_plan.tsv
    printf 'L\\tbatch\\tn_regions\\tn_pairs\\n' > sim_meta/batches.tsv
    for L in ${Ls}; do
        printf '%s\\t001\\t1\\t0\\n' "\${L}" >> sim_meta/batches.tsv
    done
    """
}
