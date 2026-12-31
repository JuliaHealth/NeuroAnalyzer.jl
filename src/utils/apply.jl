export apply

"""
    apply(obj; <keyword arguments>)

Apply a custom function to selected channels and epochs of a NEURO object.

The function string `f` must reference the signal data using the placeholder variable `obj`, which is bound to the actual channel data (a `Vector{Float64}` representing one channel × one epoch slice). The expression is parsed once and compiled into an anonymous function `obj -> f`, which is applied to each selected channel and epoch separately.

The result may be a vector (e.g. `"cumsum(obj)"`, `"obj .^ 2"`) or a single number (e.g. `"mean(obj)"`, `"maximum(obj) - minimum(obj)"`); it must be real and have the same length for every channel and epoch.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)
- `f::String`: Julia expression to evaluate, using `obj` as the signal placeholder

# Returns

- `Array{Float64, 3}`: result array, shape (channels, length of the result of `f`, epochs)

# See also

`add_channel(obj, equations)` (formulas combining channels)

# Examples

```julia
a = apply(eeg; ch = "eeg", f = "mean(obj, dims = 1)")
```
"""
function apply(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    f::String,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::Array{Float64, 3}
    # resolve channel names to integer indices
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    # number of channels
    ch_n = length(ch)
    # number of epochs
    ep_n = nepochs(obj)

    # compile the expression once into `obj -> f`; the signal is passed as an argument
    # instead of being pasted into the source text for every channel and epoch
    fn = try
        eval(Meta.parse("obj -> ($f)"))
    catch err
        throw(ArgumentError("Formula failed. Check expression `f`. Error: $err"))
    end

    # dry run to infer output shape
    # use the first selected channel (not hardcoded index 1) for a representative result
    # this also validates the formula before entering the main loop
    out_tmp = try
        Base.invokelatest(fn, obj.data[ch[1], :, 1])
    catch err
        throw(ArgumentError("Formula failed. Check expression `f`. Error: $err"))
    end

    eltype(out_tmp) <: Real || throw(
        ArgumentError(
            "Formula must return real values (got $(eltype(out_tmp))); e.g. use abs.() for complex results.",
        ),
    )

    # pre-allocate output (a scalar result occupies one element)
    result = zeros(Float64, ch_n, length(out_tmp), ep_n)

    # initialize progress bar
    progbar = Progress(
        ch_n * ep_n; dt = 1, barlen = 20, color = :white, enabled = _progress_bar(),
    )
    # compute over channels and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        try
            r = Base.invokelatest(fn, obj.data[ch[ch_idx], :, ep_idx])
            result[ch_idx, :, ep_idx] .= r isa Number ? r : vec(r)
        catch err
            throw(ArgumentError("Formula failed. Check expression `f`. Error: $err"))
        end
        # update progress bar
        _progress_bar() && next!(progbar)
    end
    _progress_bar() && finish!(progbar)

    return result
end
