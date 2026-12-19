#!/usr/bin/env nextflow

/*
 * mappability
 *
 * Empirical paired-end mappability of a set of loci (by default every
 * protein-coding gene) with UniMap.jl: plan balanced region batches, stream and
 * pre-filter error-free read pairs directly through bowtie2 + live SAM scanning
 * in memory, and score how often the fragments covering each base map back to
 * where they came from.
 *
 *   GFF + FASTA
 *        |
 *    BUILD_LOCI                  gene IDs -> loci.tsv (gene span + flanks)
 *        |
 *    PLAN_BATCHES                unimap plan: merge regions, deduplicate F<=L
 *        |                       channels, pack balanced batches (no FASTQs!)
 *        |---- sim_meta/ + batches.tsv -----------------+
 *        |                                              |
 *    ALIGN_BATCH x (n_batches x owning read lengths)    |
 *        |    3-stage MAPQ>=2 pre-filter + streaming    |
 *        |    bowtie2 + live SAM scan -> .scan.gz shard |
 *        |                                              |
 *    SCORE  <-------------------------------------------+
 *             merge shards, slab-write Zstd Zarr directly to .zarr.tar
 */

nextflow.enable.dsl = 2

include { SAMTOOLS_FAIDX } from './modules/local/samtools_faidx'
include { BOWTIE2_BUILD  } from './modules/local/bowtie2_build'
include { BUILD_LOCI     } from './modules/local/build_loci'
include { PLAN_BATCHES   } from './modules/local/plan_batches'
include { ALIGN_BATCH    } from './modules/local/align_batch'
include { SCORE          } from './modules/local/score'

// ---------------------------------------------------------------------------

def helpMessage() {
    log.info """
    mappability ${workflow.manifest.version}

      nextflow run . -profile local --unimap_project ../UniMap.jl \\
          --fasta ref.fna --gff ref.gff3 --bowtie2_index ref/bowtie2/ref \\
          --read_lengths 60,150 --fragment_lengths 50,75,100,150,200,300,400,500
      nextflow run . -profile unity  --fasta ... --gff ... --bowtie2_index ... \\
          --read_lengths ... --fragment_lengths ...
      nextflow run . -profile test,local --unimap_project ../UniMap.jl

    Input (required: --fasta, --gff, --read_lengths, --fragment_lengths)
      --fasta             reference FASTA, uncompressed; must be the one the
                          bowtie2 index was built from. A .fai beside it is reused.
      --gff               GFF3 (or GTF with --genes), optionally .gz; any source
                          (NCBI, Ensembl, GENCODE, ...) naming the same sequences
                          as the FASTA
      --bowtie2_index     bowtie2 index prefix, e.g. ref/bowtie2/ref. Omit to
                          build one from --fasta (small genomes only).
      --outdir            results directory                     [${params.outdir}]

    Loci
      --gene_biotype      take every GFF3 gene of this biotype (comma-separate
                          several)                              [${params.gene_biotype}]
      --biotype_attribute attribute holding it; auto = gene_biotype, biotype or
                          gene_type, else genes with a CDS      [${params.biotype_attribute}]
      --genes             or a file of IDs, one per line        [${params.genes ?: 'none'}]
      --upstream          flank upstream of the TSS (bp)        [${params.upstream}]
      --downstream        flank downstream of the TES (bp)      [${params.downstream}]

    Simulation grid
      --read_lengths      comma-separated read lengths          [${params.read_lengths ?: 'required'}]
      --fragment_lengths  comma-separated fragment lengths      [${params.fragment_lengths ?: 'required'}]
                          bowtie2 -X is set to the largest of these
      --step              bp between fragment starts            [${params.step}]
      --orientation       plus, minus or both                   [${params.orientation}]

    Sharding, pre-filtering and alignment
      --pairs_per_batch   read pairs per alignment task; sets the batch count
                                                                [${params.pairs_per_batch}]
      --n_batches         or a fixed number of batches per read length
                                                                [${params.n_batches ?: 'from pairs_per_batch'}]
      --prefilter         3-stage MAPQ>=2 pre-filter (exact ties + single-end
                          L-mer pre-screen; requires cutoffs in 2..30)
                                                                [${params.prefilter}]
      --dedup_channels    align identical F <= L channels once  [${params.dedup_channels}]
      --bowtie2_args      extra bowtie2 arguments               [${params.bowtie2_args ?: 'none'}]

    Scoring
      --cutoffs           fragment MAPQ cutoffs                 [${params.cutoffs}]
      --frag_mapq         min or max of the two mates' MAPQ     [${params.frag_mapq}]
      --tolerance         bp allowed from the origin            [${params.tolerance}]

    Output
      --tar_zarr          stream mappability.zarr.tar directly  [${params.tar_zarr}]
      --publish_index     publish built bowtie2 index to outdir [${params.publish_index}]
      --publish_shards    also publish the .scan.gz shards      [${params.publish_shards}]

    Software
      --unimap_project    UniMap.jl checkout, when running without containers
                                                                [${params.unimap_project ?: 'container'}]
      --julia_threads     julia threads for loci/plan/align/score [task cpus]
                          1 only to run the amd64 image under emulation

    Profiles: local, docker, apptainer, unity, aws, seqera, test
    """.stripIndent()
}

def parseInts(String name, value) {
    def items = value.toString().tokenize(',').collect { it.trim() }
    if (!items || !items.every { it ==~ /\d+/ }) {
        error "--${name} must be a comma-separated list of non-negative integers, got '${value}'"
    }
    def ints = items.collect { it as int }
    if (ints.unique(false).size() != ints.size()) {
        error "--${name} has repeated values: '${value}'"
    }
    return ints
}

/*
 * Arguments the pipeline sets itself, or that would break streaming scoring.
 * -X is derived from the fragment grid: a fragment longer than -X cannot align
 * as a proper pair, so a mismatch silently scores the longest fragments as
 * unmappable.
 */
def checkBowtie2Args(String args) {
    def forbidden = ['--no-unal', '-p', '--threads', '-x', '-1', '-2', '-U', '-S', '-b',
                     '--interleaved', '-X', '--maxins', '--un', '--al', '--un-conc', '--al-conc',
                     '--un-gz', '--al-gz', '--un-conc-gz', '--al-conc-gz']
    def bad = args.tokenize(' ').collect { it.tokenize('=')[0] }.findAll { it in forbidden }
    if (bad) {
        error "--bowtie2_args must not set ${bad.unique().join(', ')}: threads, index, inputs " +
              "and output are handled by the pipeline, -X is the largest fragment length, " +
              "and every pair must reach the scorer."
    }
}

/*
 * The six files of a bowtie2 index, small (.bt2) or large (.bt2l). Resolved
 * through file(), so a local path, a path relative to the launch directory and
 * an s3:// prefix all work.
 */
def bowtie2IndexFiles(String prefix) {
    def suffixes = ['1', '2', '3', '4', 'rev.1', 'rev.2']
    for (ext in ['bt2', 'bt2l']) {
        def files = suffixes.collect { file("${prefix}.${it}.${ext}") }
        if (files.every { it.exists() }) { return files }
    }
    error "--bowtie2_index: no complete bowtie2 index at prefix '${prefix}' " +
          "(expected ${prefix}.{1,2,3,4,rev.1,rev.2}.bt2 or .bt2l)"
}

/*
 * Whether tasks run in their containers. workflow.containerEngine is set only
 * when docker/apptainer/... is enabled in the config, but the cloud batch
 * executors always run each task in its container -- Seqera's AWS Batch
 * environments set process.executor = 'awsbatch' and no engine.
 */
def runsInContainers() {
    def executor = workflow.session.config.navigate('process.executor')?.toString()
    return workflow.containerEngine || executor in ['awsbatch', 'google-batch', 'azurebatch', 'k8s']
}

def validateParams() {
    // A bare `--read_lengths` (no value) arrives as true.
    def missing = ['fasta', 'gff', 'read_lengths', 'fragment_lengths']
        .findAll { !params[it] || params[it] instanceof Boolean }
    if (missing) {
        helpMessage()
        error "missing required parameter(s): ${missing.collect { '--' + it }.join(', ')}"
    }
    if (params.fasta.toString().endsWith('.gz')) {
        error "--fasta must be uncompressed: UniMap reads it through a samtools .fai index"
    }
    if (!params.genes && params.gff.toString() =~ /\.gtf(\.gz)?$/) {
        error "--gene_biotype selection reads GFF3 attributes; with a GTF give --genes"
    }
    def Ls = parseInts('read_lengths', params.read_lengths)
    def Fs = parseInts('fragment_lengths', params.fragment_lengths)
    if ((Ls + Fs).any { it < 1 }) {
        error "--read_lengths and --fragment_lengths must be positive"
    }
    def cuts = parseInts('cutoffs', params.cutoffs)
    if ((params.prefilter as boolean) && (cuts.min() < 2 || cuts.max() > 30)) {
        error "--cutoffs ${params.cutoffs} includes value(s) outside 2..30, which requires " +
              "--prefilter false (MAPQ>=2 pre-filtering short-circuits exact MAPQ<=1 ties before bowtie2)"
    }
    if (!(params.step.toString() ==~ /\d+/) || (params.step as int) < 1) {
        error "--step must be a positive integer"
    }
    if ((params.step as int) > Ls.min().intdiv(5)) {
        log.warn "--step ${params.step} is more than a fifth of the shortest read length " +
                 "(${Ls.min()}); per-base tracks get coarse at that spacing"
    }
    if (!(params.orientation in ['plus', 'minus', 'both'])) {
        error "--orientation must be plus, minus or both"
    }
    if (params.julia_threads && !(params.julia_threads.toString() ==~ /[1-9]\d*/)) {
        error "--julia_threads must be a positive integer"
    }
    if (!(params.frag_mapq in ['min', 'max'])) {
        error "--frag_mapq must be min or max"
    }
    if (params.n_batches != null &&
            (!(params.n_batches.toString() ==~ /\d+/) || !((params.n_batches as int) in 1..999))) {
        error "--n_batches must be between 1 and 999"
    }
    if (!(params.pairs_per_batch.toString() ==~ /[1-9]\d*/)) {
        error "--pairs_per_batch must be a positive integer"
    }
    if (!params.gene_biotype?.toString()?.trim() || !params.biotype_attribute?.toString()?.trim()) {
        error "--gene_biotype and --biotype_attribute must not be empty"
    }
    checkBowtie2Args(params.bowtie2_args ?: '')
    if ('aws' in workflow.profile.tokenize(',') && !params.aws_queue) {
        error "-profile aws needs --aws_queue (under Seqera use -profile seqera instead)"
    }
    if (!runsInContainers() && !params.unimap_project) {
        error "no container engine is enabled, so UniMap must come from a local checkout: " +
              "pass --unimap_project <UniMap.jl dir> (or export UNIMAP_PROJECT), or use " +
              "-profile docker / apptainer"
    }
    if (params.unimap_project && !runsInContainers() &&
            !file("${params.unimap_project}/Project.toml").exists()) {
        error "--unimap_project ${params.unimap_project} is not a Julia project (no Project.toml)"
    }
    return Fs.max()
}

// ---------------------------------------------------------------------------

workflow {
    if (params.help) {
        helpMessage()
        return
    }

    def fmax = validateParams()

    def fasta = file(params.fasta, checkIfExists: true)
    def gff   = file(params.gff,   checkIfExists: true)
    def fai   = file("${params.fasta}.fai")
    def genes = params.genes ? file(params.genes, checkIfExists: true)
                             : file("${projectDir}/assets/NO_GENES")
    def index_files  = params.bowtie2_index ? bowtie2IndexFiles(params.bowtie2_index.toString()) : null
    def index_name   = index_files ? index_files[0].name.replaceFirst(/\.1\.bt2l?$/, '') : fasta.baseName
    def aligner_args = (["-X ${fmax}"] + (params.bowtie2_args ? [params.bowtie2_args.toString().trim()] : [])).join(' ')

    log.info "mappability ${workflow.manifest.version}: L=${params.read_lengths} " +
             "F=${params.fragment_lengths} step=${params.step} orientation=${params.orientation} " +
             "prefilter=${params.prefilter} dedup=${params.dedup_channels} cutoffs=${params.cutoffs} " +
             "bowtie2 ${aligner_args}"
    if (!index_files) {
        log.warn "no --bowtie2_index: building one from ${fasta.name}. Fine for a test genome; " +
                 "for a large one build it once and pass --bowtie2_index."
    }

    fai_ch   = fai.exists() ? Channel.value(fai) : SAMTOOLS_FAIDX(fasta).fai
    index_ch = index_files ? Channel.value(index_files) : BOWTIE2_BUILD(fasta, index_name).index

    BUILD_LOCI(fasta, fai_ch, gff, genes)
    PLAN_BATCHES(fasta, fai_ch, BUILD_LOCI.out.loci)

    PLAN_BATCHES.out.manifest.subscribe { f ->
        def rows = f.splitCsv(sep: '\t', header: true)
        def per_L = rows.groupBy { it.L }.collectEntries { L, rs -> [L, rs.sum { it.n_pairs as long }] }
        def n_b = rows.collect { it.batch }.unique().size()
        log.info "planned ${per_L.collect { L, n -> "L=${L}: ${String.format('%,d', n)} owned pairs" }.join(', ')}; " +
                 "${n_b} batch(es), ${rows.size()} ALIGN_BATCH task(s)"
    }

    batches = PLAN_BATCHES.out.manifest
        .splitCsv(sep: '\t', header: true)
        .map { row -> [ row.L as int, row.batch, row.n_pairs as long ] }

    ALIGN_BATCH(
        batches,
        PLAN_BATCHES.out.meta.first(),
        fasta,
        fai_ch,
        index_ch,
        index_name,
        aligner_args
    )

    SCORE(
        PLAN_BATCHES.out.meta.first(),
        PLAN_BATCHES.out.manifest,
        ALIGN_BATCH.out.shard.collect(),
        ALIGN_BATCH.out.version.collect(),
        fasta,
        fai_ch,
        index_name,
        aligner_args
    )
}
