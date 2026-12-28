export intensity2od
export intensity2od!

"""
    _intensity2od(s)

Convert NIRS raw intensity signal to optical density (OD).

The optical density is defined as:

    OD = −log(|I| / Ī)

where `Ī` is the mean absolute intensity across the sample (time) dimension. The mean is computed per channel and per epoch so that the reference level adapts to each recording segment independently.

# Arguments

- `s::AbstractArray`: intensity array with axes, shape (channels, samples, epochs)

# Returns

- `od::AbstractArray`: optical density array, same shape as `s`
"""
function _intensity2od(s::AbstractArray)::AbstractArray
    od = similar(s, float(eltype(s)))
    _intensity2od!(od, s)

    return od
end

# `od` and `s` have the same shape and may not share memory
function _intensity2od!(od::AbstractArray, s::AbstractArray)::Nothing
    # mean absolute intensity per channel and epoch, shape (channels, 1, epochs)
    sm = mean(abs, s; dims = 2)

    # OD = −log(|I| / Ī); samples are processed in parallel (the channels of a sample are
    # adjacent in the memory)
    Threads.@threads for idx in CartesianIndices(axes(s)[2:3])
        @inbounds for c in axes(s, 1)
            od[c, idx] = -log(abs(s[c, idx]) / sm[c, 1, idx[2]])
        end
    end

    return nothing
end

"""
    intensity2od(obj; <keyword arguments>)

Convert NIRS intensity (RAW) channels to optical density (OD) and append the OD channels to the object. Both the original intensity channels and the new OD channels are retained.

The OD is `−log(|I| / Ī)`, where `Ī` is the mean absolute intensity of the channel in the epoch. Intensities must be finite and non-zero (an error lists the offending channels); negative intensities (e.g. after dark-current subtraction) are used as absolute values, as in Homer2/3, with a warning.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}=get_channel(obj; type = "nirs_int")`: list of channels, default is all NIRS intensity channels

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object with OD channels inserted after the optical (intensity / OD) channels

# See also

`tddr()`, `od2conc()`

# Examples

```julia
nirs = intensity2od(nirs)
nirs = tddr(nirs)
nirs = od2conc(nirs; age = 30)
```
"""
function intensity2od(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex} = get_channel(obj; type = "nirs_int"),
)::NA.NEURO
    obj_new = deepcopy(obj)
    intensity2od!(obj_new; ch = ch)

    return obj_new
end

"""
    intensity2od!(obj; <keyword arguments>)

Convert NIRS intensity (RAW) channels to optical density (OD) and append the OD channels to the object in-place. Both the original intensity channels and the new OD channels are retained.

The OD is `−log(|I| / Ī)`, where `Ī` is the mean absolute intensity of the channel in the epoch. Intensities must be finite and non-zero (an error lists the offending channels); negative intensities (e.g. after dark-current subtraction) are used as absolute values, as in Homer2/3, with a warning.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `ch::Union{String, Vector{String}, Regex}=get_channel(obj; type = "nirs_int")`: list of channels, default is all NIRS intensity channels

# Returns

- `Nothing`

# See also

`tddr()`, `od2conc()`

# Examples

```julia
intensity2od!(nirs)
tddr!(nirs)
od2conc!(nirs; age = 30)
```
"""
function intensity2od!(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex} = get_channel(obj; type = "nirs_int"),
)::Nothing
    # resolve channel names to integer indices
    ch = get_channel(obj; ch = ch)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    # validate
    length(get_channel(obj; type = "nirs_int")) > 0 ||
        throw(ArgumentError("OBJ does not contain NIRS intensity channels."))
    _check_chtype(obj, "nirs")
    _check_channels(get_channel(obj; type = "nirs_int"), ch)

    # optical channels (described by :wavelength_index and :optode_pairs) come first
    rec = obj.header.recording
    # low-pass/high-pass fields (checked before the channels are added)
    _rec_filters!(rec)
    n_opt = length(rec[:wavelength_index])
    all(<=(n_opt), ch) ||
        throw(
            ArgumentError(
                "NIRS intensity channels are not described by the wavelength index.",
            ),
        )

    # intensities must be finite and non-zero (log of 0 is -Inf); negative values (e.g. after
    # dark-current subtraction) are used as absolute values, as in Homer2/3
    s = @view(obj.data[ch, :, :])
    bad_f, bad_z, bad_n = (zeros(Bool, length(ch)) for _ = 1:3)
    @inbounds for idx in CartesianIndices(axes(s)[2:3]), c in axes(s, 1)
        v = s[c, idx]
        bad_f[c] |= !isfinite(v)
        bad_z[c] |= iszero(v)
        bad_n[c] |= v < 0
    end
    any(bad_f) && throw(
        ArgumentError(
            "Non-finite intensities in channel(s): $(join(rec[:label][ch[bad_f]], ", "))",
        ),
    )
    any(bad_z) && throw(
        ArgumentError(
            "Zero intensities in channel(s): $(join(rec[:label][ch[bad_z]], ", ")); OD is undefined (mark them as bad or remove them).",
        ),
    )
    any(bad_n) && _warn(
        "Negative intensities in channel(s): $(join(rec[:label][ch[bad_n]], ", ")); absolute values are used.",
    )

    # new channel layout: [optical channels | OD(ch) | remaining channels], so that the
    # optical channels (including the new OD channels) stay described by the header
    opt = 1:n_opt
    rest = (n_opt + 1):size(obj.data, 1)
    # fields of channels of other types (e.g. EEG)
    _rec_insert_ch_fields!(rec, n_opt, length(ch), size(obj.data, 1))
    data_new = _data_insert_ch(obj.data, n_opt, length(ch))
    _intensity2od!(@view(data_new[n_opt .+ (1:length(ch)), :, :]), s)
    obj.data = data_new
    r = obj.header.recording
    # OD channels: same wavelength and optode pair as their intensity channels
    r[:wavelength_index] = vcat(rec[:wavelength_index], rec[:wavelength_index][ch])
    r[:optode_pairs] = vcat(rec[:optode_pairs], rec[:optode_pairs][ch, :])
    r[:channel_type] =
        vcat(rec[:channel_type][opt], fill("nirs_od", length(ch)), rec[:channel_type][rest])
    # " OD" suffix distinguishes the OD channels from the intensity channels
    r[:label] = vcat(rec[:label][opt], rec[:label][ch] .* " OD", rec[:label][rest])
    # OD is dimensionless
    r[:unit] = vcat(rec[:unit][opt], fill("", length(ch)), rec[:unit][rest])
    # OD channels inherit the filters of their intensity channels
    r[:lowpass] = vcat(rec[:lowpass][opt], rec[:lowpass][ch], rec[:lowpass][rest])
    r[:highpass] = vcat(rec[:highpass][opt], rec[:highpass][ch], rec[:highpass][rest])
    r[:notch] = vcat(rec[:notch][opt], copy.(rec[:notch][ch]), rec[:notch][rest])
    # OD channels inherit the bad-channel flags of their intensity channels
    r[:bad_channel] =
        vcat(rec[:bad_channel][opt], rec[:bad_channel][ch], rec[:bad_channel][rest])
    r[:channel_order] = _sort_channels(r[:channel_type])

    _history!(obj, "intensity2od", (; ch))

    return nothing
end
