export topo_var
export diss

"""
    topo_var(obj; <keyword arguments>)

Calculate the variance across channels at each time point of an ERP/ERF object (epoch 1 = the trial-averaged waveform), returning a time series of spatial variability.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object: must be an ERP or ERF object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)

# Returns

- `Vector{Float64}`: topographical variance

# See also

`diss()`, `erp_gfp()`

# Examples

```julia
erp = average_epochs(epoch(eeg; marker_value = "s70", offset = 0.2, ep_len = 1))
v = topo_var(erp; ch = "eeg")
```
"""
function topo_var(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::Vector{Float64}
    # validate
    datatype(obj) in ["erp", "erf"] ||
        throw(ArgumentError("topo_var() should be applied for ERP or ERF object only."))

    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    return dropdims(var(@view(obj.data[ch, :, 1]); dims = 1); dims = 1)
end

"""
    _diss(s1, s2)

Calculate Global Dissimilarity and Spatial Correlation (Lehmann & Skrandies 1980). Measure how different two average-referenced, GFP-normalised scalp topographies are at each time point:

- gd[t] = √( Σ_ch (g1[ch,t] - g2[ch,t])² / n_ch ) ∈ [0, 2]
- sc[t] = 1 - gd[t]² / 2  =  0.5 · (2 - gd[t]²) ∈ [-1, 1]

DISS = 0 (gd = 0) means identical topographies; DISS = 2 means opposite.

Spatial correlation is the linear rescaling of DISS onto [-1, 1].

# Arguments

- `s1::AbstractMatrix`: signal matrix (channels, samples)
- `s2::AbstractMatrix`: signal matrix (channels, samples)

# Returns

Named tuple:

- `gd::Vector{Float64}`: global dissimilarity ∈ [0, 2], one value per time point
- `sc::Vector{Float64}`: spatial correlation ∈ [-1, 1], one value per time point
"""
function _diss(
    s1::AbstractMatrix,
    s2::AbstractMatrix,
)::@NamedTuple{
    gd::Vector{Float64},
    sc::Vector{Float64},
}
    # validate
    size(s1) == size(s2) || throw(ArgumentError("s1 and s2 must have the same size."))

    # number of channels
    ch_n = size(s1, 1)

    # average reference, then GFP normalization (unit population SD across channels)
    g1 = erp_gfp_norm(s1 .- mean(s1; dims = 1))
    g2 = erp_gfp_norm(s2 .- mean(s2; dims = 1))

    # pre-allocate outputs
    gd = zeros(size(s1, 2))
    sc = zeros(size(s1, 2))

    # single-threaded: each iteration is only ch_n operations, so threading gives no speed-up
    @inbounds for idx in axes(s1, 2)
        # Global dissimilarity: RMS difference of GFP-normalized topographies
        # Σ(a-b)² computed without allocating a temporary difference vector
        gd[idx] = sqrt(sum(i -> abs2(g1[i, idx] - g2[i, idx]), axes(g1, 1)) / ch_n)

        # Spatial correlation: linear rescaling of gd² onto [-1, 1].
        # sc = 1 - gd²/2 = 0.5*(2 - gd²). Computed from the already-stored gd[idx] so no re-calculation is needed
        sc[idx] = 0.5 * (2 - gd[idx]^2)
    end

    return (; gd, sc)
end

"""
    diss(obj1, obj2; <keyword arguments>)

Calculate DISS (global dissimilarity) and spatial correlation for two NEURO objects.

Operates on ERP/ERF objects only and uses epoch 1 (the trial-averaged waveform).

# Arguments

- `obj1::NeuroAnalyzer.NEURO`: input NEURO object: must be an ERP or ERF object
- `obj2::NeuroAnalyzer.NEURO`: input NEURO object: must be an ERP or ERF object
- `ch1::Union{String, Vector{String}, Regex}`: channel name(s) in `obj1`
- `ch2::Union{String, Vector{String}, Regex}`: channel name(s) in `obj2`
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)

# Returns

Named tuple:

- `gd::Vector{Float64}`: global dissimilarity ∈ [0, 2], one value per time point
- `sc::Vector{Float64}`: spatial correlation ∈ [-1, 1], one value per time point

# See also

`topo_var()`, `erp_gfp()`

# Examples

```julia
e = epoch(eeg; marker_value = ["s70", "s71"], offset = 0.2, ep_len = 1)
a = average_epochs(e; condition = "s70")
b = average_epochs(e; condition = "s71")
d = diss(a, b; ch1 = "eeg", ch2 = "eeg")
d.gd   # global dissimilarity of the maps at each time point
```
"""
function diss(
    obj1::NA.NEURO,
    obj2::NA.NEURO;
    ch1::Union{String, Vector{String}, Regex},
    ch2::Union{String, Vector{String}, Regex},
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::@NamedTuple{
    gd::Vector{Float64},
    sc::Vector{Float64},
}
    # validate
    datatype(obj1) in ["erp", "erf"] ||
        throw(ArgumentError("diss() must be applied to ERP or ERF object only."))
    datatype(obj2) in ["erp", "erf"] ||
        throw(ArgumentError("diss() must be applied to ERP or ERF object only."))
    datatype(obj1) == datatype(obj2) ||
        throw(ArgumentError("OBJ1 and OBJ2 must have the same data type."))
    sr(obj1) == sr(obj2) ||
        throw(ArgumentError("OBJ1 and OBJ2 must have the same sampling rate."))
    epoch_len(obj1) == epoch_len(obj2) ||
        throw(ArgumentError("OBJ1 and OBJ2 must have the same epoch lengths."))

    # resolve the channel pairs (user order kept, bad pairs removed)
    ch1, ch2 = _ch_pairs(obj1, ch1, obj2, ch2, exclude_bad_channels)
    isempty(ch1) && throw(ArgumentError("No channels selected."))
    isempty(ch2) && throw(ArgumentError("No channels selected."))
    _check_channels(ch1, ch2)

    return _diss(
        @view(obj1.data[ch1, :, 1]),
        @view(obj2.data[ch2, :, 1]),
    )
end
