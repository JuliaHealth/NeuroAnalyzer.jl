export erp_gfp
export erp_gfp_norm

"""
    _erp_gfp(s)

Calculate GFP (Global Field Power).

GFP is the population standard deviation across all selected channels at each time point. It is zero when all channels agree and maximal when they diverge. GFP peaks may reflect "interesting" brain activity warranting further investigation.

# Arguments

- `s::AbstractMatrix`: signal matrix (channels, samples)

# Returns

- `Vector{Float64}`: GFP at each time point (length = number of samples)

# Notes

GFP is the population standard deviation across all channels at each time point. It is zero when all channels have identical values and maximal when channel activity is maximally divergent.

GFP(t) = std_channels( s[:, t] )

This is used internally by diss() to make amplitudes comparable.
"""
function _erp_gfp(s::AbstractMatrix)::Vector{Float64}
    # GFP = population std across channels at each time point
    # dropdims removes the trailing singleton dimension left by std(..., dims=1) without allocating a copy
    g = dropdims(std(s; dims = 1, corrected = false); dims = 1)

    return g
end

"""
    erp_gfp_norm(s)

Normalize a signal matrix by its GFP (Global Field Power).

Each column (time point) is divided by the GFP value at that time, so that the resulting matrix has unit standard deviation across channels at every sample. Returns the original matrix unchanged at any time point where GFP = 0.

# Arguments

- `s::AbstractMatrix`: signal matrix (channels, samples)

# Returns

- `Matrix{Float64}`: GFP-normalised signal (channels × samples)

# See also

`erp_gfp()`
"""
function erp_gfp_norm(s::AbstractMatrix)::Matrix{Float64}
    g = _erp_gfp(s)

    # pre-allocate output
    gn = similar(s, Float64)

    # divide each channel row by the GFP vector element-wise (g' broadcasts across rows);
    # time points with GFP = 0 are left unchanged
    @. gn = ifelse(g' == 0, s, s / g')

    return gn
end

"""
    erp_gfp(obj; <keyword arguments>)

Calculate GFP (Global Field Power).

GFP is the population standard deviation across all selected channels at each time point for a NEURO object.

It is zero when all channels agree and maximal when they diverge. GFP peaks may reflect "interesting" brain activity warranting further investigation.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)
- `norm::Bool=false`: if true, return the GFP-normalised signal instead of GFP values

# Returns

- `Union{Vector{Float64}, Matrix{Float64}}`: GFP values over time (norm=false) or the GFP-normalized signal matrix (norm=true)

# Notes

GFP is the population standard deviation across all channels at each time point. It is zero when all channels have identical values and maximal when channel activity is maximally divergent.

GFP(t) = std_channels( s[:, t] )

# See also

`diss()`, `topo_var()`, `erp_gfp_norm()`, `plot_gfp()`

# Examples

```julia
erp = average_epochs(epoch(eeg; marker_value = "s70", offset = 0.2, ep_len = 1))
g = erp_gfp(erp; ch = "eeg")
plot_gfp(erp.epoch_time, g)
```
"""
function erp_gfp(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    norm::Bool = false,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::Union{Vector{Float64}, Matrix{Float64}}
    # validate
    _check_datatype(obj, ["erp", "erf"])

    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))
    length(ch) > 1 || throw(ArgumentError("More than 1 channel must be selected."))

    s = @view obj.data[ch, :, 1]

    return norm ? erp_gfp_norm(s) : _erp_gfp(s)
end
