export tconv
export tconv!

"""
    _tconv(s; <keyword arguments>)

Performs convolution in the time domain.

# Arguments

- `s::AbstractVector`: signal vector
- `kernel::AbstractVector`

# Returns

- `Union{Vector{Float64}, Vector{ComplexF64}}`: convoluted signal
"""
function _tconv(
    s::AbstractVector;
    kernel::AbstractVector,
)::Union{Vector{Float64}, Vector{ComplexF64}}
    # kernels of other types, e.g. integers
    kernel = eltype(kernel) <: Complex ? ComplexF64.(kernel) : Float64.(kernel)
    s_conv = DSP.conv(s, kernel)
    return _remove_kernel(s_conv, kernel)
end

"""
    _tconv(s; <keyword arguments>)

Perform convolution in the time domain for a 3-D signal array.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `kernel::AbstractVector`: convolution kernel

# Returns

- `Union{Array{Float64, 3}, Array{ComplexF64, 3}}`: convoluted signal
"""
function _tconv(
    s::AbstractArray;
    kernel::AbstractVector,
)::Union{Array{Float64, 3}, Array{ComplexF64, 3}}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # number of channels
    ch_n = size(s, 1)
    # number of epochs
    ep_n = size(s, 3)

    # pre-allocate output
    s_new = zeros(eltype(kernel) <: Complex ? ComplexF64 : Float64, size(s))

    # initialize progress bar
    progbar = Progress(
        ep_n * ch_n; dt = 1, barlen = 20, color = :white, enabled = _progress_bar(),
    )

    # calculate over channels and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        s_new[ch_idx, :, ep_idx] = _tconv(@view(s[ch_idx, :, ep_idx]), kernel = kernel)
        # update progress bar
        _progress_bar() && next!(progbar)
    end
    _progress_bar() && finish!(progbar)

    return s_new
end

"""
    tconv(obj; <keyword arguments>)

Perform convolution in the time domain.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `kernel::AbstractVector`: convolution kernel

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object with the convolved signal
- `Array{ComplexF64, 3}`: convolved signal, if the kernel is complex

# See also

`generate_window()`, `filter_mavg()`

# Examples

```julia
# smoothing with a window of 11 samples
k = generate_window(:hann, 11)
eeg = tconv(eeg; ch = "eeg", kernel = k ./ sum(k))
```
"""
function tconv(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    kernel::AbstractVector,
)::Union{NA.NEURO, Array{ComplexF64, 3}}
    # complex kernel: the complex result is returned, obj is not modified (no copy needed)
    eltype(kernel) <: Complex && return tconv!(obj; ch = ch, kernel = kernel)

    obj_new = deepcopy(obj)
    tconv!(obj_new; ch = ch, kernel = kernel)

    return obj_new
end

"""
    tconv!(obj; <keyword arguments>)

Perform convolution in the time domain in-place.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `kernel::AbstractVector`: convolution kernel

# Returns

- `Nothing`
- `Array{ComplexF64, 3}`: convolved signal, if the kernel is complex (`obj` is not modified)

# See also

`generate_window()`, `filter_mavg()`

# Examples

```julia
# smoothing with a window of 11 samples
k = generate_window(:hann, 11)
tconv!(eeg; ch = "eeg", kernel = k ./ sum(k))
```
"""
function tconv!(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    kernel::AbstractVector,
)::Union{Nothing, Array{ComplexF64, 3}}
    # resolve channel names to integer indices
    ch = get_channel(obj; ch = ch)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    _info(
        "Output aligned with the input: group delay of $(_group_delay(kernel)) samples removed",
    )
    # complex result: returned, obj is not modified
    eltype(kernel) <: Complex && return _tconv(obj.data[ch, :, :]; kernel = kernel)

    obj.data[ch, :, :] = _tconv(obj.data[ch, :, :]; kernel = kernel)
    _history!(obj, "tconv", (; ch, kernel))

    return nothing
end
