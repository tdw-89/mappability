#!/usr/bin/env julia
#
# julia --project=<UniMap.jl> test/check_scores.jl equal [--min-site-mapq Q] <scoresA> <scoresB>
# julia --project=<UniMap.jl> test/check_scores.jl expect <scores>
#
# <scores> is a `unimap score` output directory with mappability.zarr unpacked.
#
# equal   every Zarr array and every Parquet table is identical between the two.
#         Tables are compared as row sets: bleed/site rows come out of Dicts,
#         whose order is not part of the result. When comparing a MAPQ>=2
#         pre-filtered run against an unfiltered BAM run scored at cutoffs >= 2,
#         pass `--min-site-mapq 2` so random MAPQ 0-1 tie placements in the
#         unfiltered BAM's misplaced_sites.parquet are ignored.
# expect  the fixture's planted features come out as they must (see
#         test/make_fixture.py).

using DataFrames, Parquet, Zarr

const FAILED = Ref(0)
check(ok::Bool, what) = (println(ok ? "  ok   " : "  FAIL ", what); ok || (FAILED[] += 1); ok)

function opt_table(dir, name)
    p = joinpath(dir, "$name.parquet")
    return isfile(p) ? DataFrame(read_parquet(p); copycols=true) : nothing
end

function equal(a, b; min_site_mapq::Int=0)
    za = zopen(joinpath(a, "mappability.zarr"); consolidated=true)
    zb = zopen(joinpath(b, "mappability.zarr"); consolidated=true)
    check(sort(collect(keys(za.arrays))) == sort(collect(keys(zb.arrays))), "same Zarr arrays")
    for name in sort(collect(keys(za.arrays)))
        haskey(zb.arrays, name) || continue
        x, y = za.arrays[name][:], zb.arrays[name][:]
        check(size(x) == size(y) && x == y, "Zarr $name identical ($(length(x)) values, $(sum(Float64, x)) total)")
    end
    check(za.attrs["loci"] == zb.attrs["loci"], "Zarr locus table identical")

    for name in ("misplacement_summary", "bleed_matrix", "misplaced_sites")
        ta, tb = opt_table(a, name), opt_table(b, name)
        if name == "misplaced_sites" && min_site_mapq > 0
            ta !== nothing && (ta = ta[ta.fragment_mapq .>= min_site_mapq, :])
            tb !== nothing && (tb = tb[tb.fragment_mapq .>= min_site_mapq, :])
            (ta !== nothing && nrow(ta) == 0) && (ta = nothing)
            (tb !== nothing && nrow(tb) == 0) && (tb = nothing)
        end
        if ta === nothing && tb === nothing
            check(true, "$name identical (0 rows / omitted)")
        elseif ta === nothing || tb === nothing
            na = ta === nothing ? 0 : nrow(ta)
            nb = tb === nothing ? 0 : nrow(tb)
            check(false, "$name row count mismatch ($na vs $nb)")
        else
            check(names(ta) == names(tb) && nrow(ta) == nrow(tb) &&
                  Set(map(Tuple, eachrow(ta))) == Set(map(Tuple, eachrow(tb))),
                  "$name identical ($(nrow(ta)) rows)")
        end
    end
end

function expect(dir)
    s = opt_table(dir, "misplacement_summary")
    check(s !== nothing, "misplacement_summary.parquet present") || return
    cuts = Set(Int.(s.mapq_cutoff))
    at(locus, cutoff) = s[(s.locus_id .== locus) .& (s.mapq_cutoff .== cutoff), :]
    frac(locus, cutoff) = (d = at(locus, cutoff); sum(d.n_correct_kept) / sum(d.n_fragments))

    loci = Set(s.locus_id)
    check(issubset(Set(["dupA", "uniqB", "nearC", "edgeD", "revE", "nblkF", "sameG"]), loci),
          "all 7 protein-coding loci scored")
    check(isempty(intersect(loci, Set(["lnc1", "pseudo1", "rna-lnc1", "gene-pseudo1"]))),
          "lncRNA and pseudogene not selected")

    for locus in ("uniqB", "nearC", "edgeD", "revE", "sameG")
        f = frac(locus, 2)
        check(f > 0.99, "$locus (unique sequence): Pr(map back, MAPQ>=2) = $(round(f; digits=4)) > 0.99")
    end
    f2 = frac("dupA", 2)
    check(f2 < 0.2, "dupA (paralog on chr2): Pr(map back, MAPQ>=2) = $(round(f2; digits=4)) < 0.2")

    if 0 in cuts
        f0 = frac("dupA", 0)
        check(f0 > 0.3 && f0 < 0.7, "dupA at MAPQ>=0 is a coin flip between the copies: $(round(f0; digits=4))")
        b = opt_table(dir, "bleed_matrix")
        check(b !== nothing && any((b.origin_locus .== "dupA") .& (b.mapq_cutoff .== 0) .& (b.n_fragments .> 0)),
              "dupA fragments land elsewhere at MAPQ>=0 (bleed_matrix)")
    else
        check(sum(at("dupA", 2).n_wrong_kept) == 0, "dupA at MAPQ>=2 removes tied misplacements")
    end

    c0 = minimum(cuts)
    nskip = sum(at("nblkF", c0).n_skipped_N)
    check(nskip > 0, "nblkF: $nskip fragments skipped for the N block")
    check(sum(at("uniqB", c0).n_skipped_N) == 0, "uniqB: no N-skipped fragments")
    check(sum(at("uniqB", c0).n_missing) == 0 && sum(at("dupA", c0).n_missing) == 0,
          "no simulated fragment missing from the shards")

    z = zopen(joinpath(dir, "mappability.zarr"); consolidated=true)
    check(sort(Int.(z.arrays["L"][:])) == [30, 50], "Zarr holds L = 30, 50")
    check(eltype(z.arrays["n_ectopic"]) == UInt16, "Zarr n_ectopic is saturating UInt16")
end

args = copy(ARGS)
mode = isempty(args) ? "" : popfirst!(args)
if mode == "equal"
    min_q = 0
    if length(args) >= 2 && args[1] == "--min-site-mapq"
        popfirst!(args)
        min_q = parse(Int, popfirst!(args))
    end
    length(args) == 2 || (println(stderr, "usage: check_scores.jl equal [--min-site-mapq Q] <scoresA> <scoresB>"); exit(2))
    equal(args[1], args[2]; min_site_mapq=min_q)
elseif mode == "expect" && length(args) == 1
    expect(args[1])
else
    println(stderr, "usage: check_scores.jl equal [--min-site-mapq Q] <scoresA> <scoresB> | expect <scores>")
    exit(2)
end
FAILED[] == 0 || exit(1)
