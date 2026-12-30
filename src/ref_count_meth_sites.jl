export count_meth_sites!

"""
    count_meth_sites!(sample, index, counts)

Count pseudo-BED fragment endpoints matching reference cut sites
using a shared coordinate index and a preallocated count vector.
"""
function count_meth_sites!(sample::AbstractString, index::Dict{String, Dict{Int, Int}}, counts::AbstractVector{<:Integer})

    sample_name = string(sample, ".bed")

    fill!(counts, 0)

    reader = open(BED.Reader, sample_name)

    println("Processing $sample_name")

    try
        for record in reader

            sites = get(index, BED.chrom(record), nothing)
            isnothing(sites) && continue

            j = get(sites, BED.chromstart(record) + 1, 0)
            j > 0 && (counts[j] += 1)

            j = get(sites, BED.chromend(record) - 1, 0)
            j > 0 && (counts[j] += 1)

        end
    finally
        close(reader)
    end

    return nothing
end