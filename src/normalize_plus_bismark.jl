using Statistics: quantile

export normalize_plus_bismark
export normalize_cut_sites_bismark

"""
    normalize_plus_bismark(df::DataFrame; depth_quantile::Real=1.0)

Normalize read counts per million and round to the nearest integer.
Estimate locus-specific reference depths using a quantile of
normalized counts to mitigate outliers (default: maximum).
"""

function normalize_plus_bismark(df::DataFrame; depth_quantile::Real=1.0)
    @assert 0 < depth_quantile <= 1
    sample_names = names(df, Not(r"Chrom|End|Range|Start|Empty|Strand"))

    meth_counts_norm = mapcols(col -> col .* 1_000_000 / sum(col), df, cols=sample_names)
    meth_counts_norm_filt = meth_counts_norm[sum.(eachrow(meth_counts_norm[!, sample_names])) .>= 10, :]

    mapcols!(
        col -> round.(Int, col),
        meth_counts_norm_filt, cols=sample_names)

    max_values = map(eachrow(meth_counts_norm_filt[!, sample_names])) do row
        positive = filter(>(0), collect(row))
        isempty(positive) ? 0 : round(Int, quantile(positive, depth_quantile))
    end

    for sample in sample_names
        to_bismark(sample, max_values, meth_counts_norm_filt)
    end
end


function normalize_cut_sites_bismark(df::DataFrame; depth_quantile::Real=1.0, min_occupancy::Real=0.0)
    @assert 0 < depth_quantile <= 1

    sample_names = names(df, Not(r"Chrom|Pos"))

    @assert 0 <= min_occupancy <= 1
    
    counts = df[!, sample_names]
    occupancy = map(row -> count(>(0), row) / length(row), eachrow(counts))
    
    df_filtered = df[(occupancy .>= min_occupancy) .& (sum.(eachrow(counts)) .>= 10), :]

    meth_counts_norm = mapcols(col -> col .* 1_000_000 / sum(col), df_filtered, cols=sample_names)

    mapcols!(
        col -> round.(Int, col),
        meth_counts_norm, cols=sample_names)

    max_values = map(eachrow(meth_counts_norm[!, sample_names])) do row
        positive = filter(>(0), collect(row))
        isempty(positive) ? 0 : round(Int, quantile(positive, depth_quantile))
    end

    for sample in sample_names
        ref_cut_sites_to_bismark(sample, max_values, meth_counts_norm)
    end
end