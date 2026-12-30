using ArgParse

using Pkg
Pkg.activate(".")

using Base.Threads
using BED
using BioSequences
using CSV 
using DataFrames
using GenomicFeatures
using FASTX
using methddRAD
using XAM

"""
    parse_commandline()
Parses command-line arguments
"""
function parse_commandline()
    s = ArgParseSettings(description="Get methylation estimates from methddRAD type of data")

    @add_arg_table! s begin
        "--merged_bam","-m"
            help = "Provide the path to the merged bam file."
            required = false
            arg_type = String
        "--bam_files","-b"
            help = "Text file containing paths to BAM files, one per line."
            required = true
            arg_type = String
        "--samples","-s"
            help = "List of sample names"
            required = true
            arg_type = String
        "--guided"
            help = "Prior information about the expected cutting sites in the genome"
            action = :store_true
        "--genome"
            help = "Provide the reference genome file"
            required = false
            arg_type = String
        "--depth-quantile"
            help = "Reference depth quantile for outlier mitigation (0, 1]."
            arg_type = Float64
            default = 1.0
        "--min-occupancy"
            help = "Minimum proportion of samples with positive depth."
            arg_type = Float64
            default = 0.0
        
    end
    return parse_args(s)
end

function main()
    parsed_args = parse_commandline()
    println("✅ Arguments parsed. Activating environment and loading packages...")
    
    depth_quantile = parsed_args["depth-quantile"]
    @assert 0 < depth_quantile <= 1
    println("Reference depth quantile: ", depth_quantile)
    
    min_occupancy= parsed_args["min-occupancy"]

    if !parsed_args["guided"] && isnothing(parsed_args["merged_bam"])
        error("The --merged_bam is needed when not using --guided")
    end
    
    if parsed_args["guided"] && isnothing(parsed_args["genome"])
        error("The --genome is needed when using --guided")
    end
    
    bam_list = abspath(parsed_args["bam_files"])  # Read BAM paths from text file
    bams = filter(x -> !isempty(x), strip.(readlines(bam_list)))

    bams = [isabspath(bam) ? normpath(bam) : normpath(joinpath(dirname(bam_list), bam)) for bam in bams]

    @assert !isempty(bams) "No BAM files provided"
    @assert all(isfile, bams) "One or more BAM files do not exist"
    @assert allunique(basename.(bams)) "Duplicate BAM filenames"

    samples = readlines(parsed_args["samples"]) # file with sample names

    @assert length(samples) == length(bams) "BAM and sample counts differ"
    @assert allunique(samples) "Duplicate sample names"

    println("✅ Loaded $(length(bams)) BAM files")

    # Create pseudo BED files for each sample
    @threads for bam in bams
        bam_to_sorted_bed(bam)
    end

    if !parsed_args["guided"]
        println("Will run a de novo approach to create a catalogue with observed sites")
        merged_bam = parsed_args["merged_bam"]

        merged_catalog(merged_bam)
        catalog = "catalog_genomic_locations.bed"
        catalog_locations = nothing

        try
            isfile(catalog) || error("Catalogue file not found")
            println("✅ Successfully created the catalogue with genomic locations")
            catalog_locations = DataFrame(CSV.File(catalog, header=[:Chrom, :Start, :End, :Range, :Empty, :Strand]))
        catch e
            println("❌ Error during catalogue creation", e)
            exit(1)
        end

        matrix = zeros(Int, nrow(catalog_locations), length(samples))
        df_counts = hcat(catalog_locations, DataFrame(matrix, samples))

        features = Dict(key_name = string(seqname(record), ":", leftposition(record), "-", rightposition(record)) => 0
                                for record in BED.Reader(open(catalog)))
        
        #features = Dict(key_name = string(seqname(record),":",leftposition(record),"-",rightposition(record)) => 0 
        #                    for record in BED.Reader(open("catalog_genomic_locations.bed")))
        for sample in samples
            feature_counts!(sample, catalog, df_counts, features)
        end

        CSV.write("feature_counts_raw.txt", df_counts, delim="\t")
        normalize_cut_sites_bismark(df_counts; depth_quantile=depth_quantile, min_occupancy=min_occupancy)

    else
        fasta = parsed_args["genome"]
        cut_sites = all_cut_sites(fasta)
        df_cut_sites = CSV.read("cut_sites.csv", DataFrame)
        matrix = zeros(Int, length(cut_sites), length(samples))
        df_counts = hcat(df_cut_sites, DataFrame(matrix, samples))

        # coordinate index
        index = Dict{String, Dict{Int, Int}}()
        
        for (j, (chr, pos)) in enumerate(zip(df_counts.Chrom, df_counts.Pos))
        
            sites = get!(index, String(chr)) do
                Dict{Int, Int}()
            end
        
            sites[Int(pos)] = j
        end
        
        # Preallocate column references before multithreading
        columns = [df_counts[!, sample] for sample in samples]
        
        @threads for i in eachindex(samples)
            count_meth_sites!(samples[i], index, columns[i])
        end

        CSV.write("feature_counts_raw.txt", df_counts, delim="\t")
        normalize_cut_sites_bismark(df_counts; depth_quantile=depth_quantile, min_occupancy=min_occupancy)
    end
end

main()