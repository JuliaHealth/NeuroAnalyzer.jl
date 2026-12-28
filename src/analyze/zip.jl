export zipratio

"""
    zipratio(obj)

Calculate the zip ratio for a NEURO object data as a measure of signal complexity.

The zip ratio is defined as the size of the data after maximal compression (Deflate, the method of ZIP files, level 9) divided by the size of the raw (uncompressed) CSV export. Lower values indicate lower complexity (higher compressibility).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object

# Returns

- `Float64`: ratio of compressed to uncompressed data size

# See also

`hfd()`, `hjorth()`, `ghexp()`, `dirinrg()`
"""
function zipratio(obj::NA.NEURO)::Float64
    # the temporary folder is removed at the end, also after an error
    return mktempdir() do dir
        csv_path = joinpath(dir, "data.csv")

        # export the signal data to CSV (no headers/names to minimize
        # non-signal content that could skew the compression ratio)
        export_csv(
            obj;
            file_name = csv_path,
            names = false,
            header = false,
            epoch_time = false,
            markers = false,
            locs = false,
            history = false,
        )

        raw_size = filesize(csv_path)

        # guard against a degenerate empty export
        raw_size == 0 &&
            throw(ArgumentError("Exported CSV is empty; cannot compute zip ratio."))

        _info("Compressing exported data to estimate signal complexity")

        # only the size is needed: the compressed data are read in parts and not kept
        zip_size = open(csv_path) do fid
            io = CodecZlib.DeflateCompressorStream(fid; level = 9)
            buffer = Vector{UInt8}(undef, 2^16)
            n = 0
            while !eof(io)
                n += readbytes!(io, buffer)
            end
            close(io)
            return n
        end

        return zip_size / raw_size
    end
end
