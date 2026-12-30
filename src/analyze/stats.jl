export epoch_stats
export channel_stats

"""
    epoch_stats(obj; <keyword arguments>)

Calculate epochs statistics for a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true`, bad segments (markers of type `"BAD"`) of a continuous signal are not used: their samples are removed and the remaining parts are joined; the differences between consecutive samples (`_diff` statistics) are computed within the good parts only (default: the `exclude_bad_segments` preference, see `set_exclude_bad_segments()`)

# Returns

Named tuple:

- `e_mean::Vector{Float64}`: mean
- `e_median::Vector{Float64}`: median
- `e_std::Vector{Float64}`: standard deviation
- `e_var::Vector{Float64}`: variance
- `e_kurt::Vector{Float64}`: kurtosis
- `e_skew::Vector{Float64}`: skewness
- `e_mean_diff::Vector{Float64}`: mean diff value
- `e_median_diff::Vector{Float64}`: median diff value
- `e_max_dif::Vector{Float64}`: max difference
- `e_dev_mean::Vector{Float64}`: deviation of the epoch mean from the mean of all epochs

# See also

`channel_stats()`, `describe()`, `summary_stats()`

# Examples

```julia
e = epoch(eeg; ep_len = 10)
s = epoch_stats(e)
s.e_var
```
"""
function epoch_stats(
    obj::NA.NEURO;
    exclude_bad_segments::Bool = _exclude_bad_segments(),
)::@NamedTuple{
    e_mean::Vector{Float64},
    e_median::Vector{Float64},
    e_std::Vector{Float64},
    e_var::Vector{Float64},
    e_kurt::Vector{Float64},
    e_skew::Vector{Float64},
    e_mean_diff::Vector{Float64},
    e_median_diff::Vector{Float64},
    e_max_dif::Vector{Float64},
    e_dev_mean::Vector{Float64},
}
    ep_n = nepochs(obj)
    x = _seg_data(obj, 1:nchannels(obj), exclude_bad_segments)
    d = _seg_diff(obj, 1:nchannels(obj), exclude_bad_segments)

    e_mean = zeros(ep_n)
    e_median = zeros(ep_n)
    e_std = zeros(ep_n)
    e_var = zeros(ep_n)
    e_kurt = zeros(ep_n)
    e_skew = zeros(ep_n)
    e_mean_diff = zeros(ep_n)
    e_median_diff = zeros(ep_n)
    e_max_dif = zeros(ep_n)
    e_dev_mean = zeros(ep_n)

    @inbounds for ep_idx = 1:ep_n
        e_mean[ep_idx] = mean(@view(x[:, :, ep_idx]))
        e_median[ep_idx] = median(@view(x[:, :, ep_idx]))
        e_std[ep_idx] = std(@view(x[:, :, ep_idx]))
        e_var[ep_idx] = var(@view(x[:, :, ep_idx]))
        e_kurt[ep_idx] = kurtosis(@view(x[:, :, ep_idx]))
        e_skew[ep_idx] = skewness(@view(x[:, :, ep_idx]))
        e_mean_diff[ep_idx] = mean(@view(d[:, :, ep_idx]))
        e_median_diff[ep_idx] = median(@view(d[:, :, ep_idx]))
        e_max_dif[ep_idx] =
            maximum(@view(x[:, :, ep_idx])) - minimum(@view(x[:, :, ep_idx]))
    end
    # deviation from the grand mean
    e_dev_mean .= e_mean .- mean(x)

    return (;
        e_mean,
        e_median,
        e_std,
        e_var,
        e_kurt,
        e_skew,
        e_mean_diff,
        e_median_diff,
        e_max_dif,
        e_dev_mean,
    )
end

"""
    channel_stats(obj; <keyword arguments>)

Calculate channels statistics per epoch for a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true`, bad segments (markers of type `"BAD"`) of a continuous signal are not used: their samples are removed and the remaining parts are joined; the differences between consecutive samples (`_diff` statistics) are computed within the good parts only (default: the `exclude_bad_segments` preference, see `set_exclude_bad_segments()`)

# Returns

Named tuple:

- `c_mean::Matrix{Float64}`: mean
- `c_median::Matrix{Float64}`: median
- `c_std::Matrix{Float64}`: standard deviation
- `c_var::Matrix{Float64}`: variance
- `c_kurt::Matrix{Float64}`: kurtosis
- `c_skew::Matrix{Float64}`: skewness
- `c_mean_diff::Matrix{Float64}`: mean diff value
- `c_median_diff::Matrix{Float64}`: median diff value
- `c_max_dif::Matrix{Float64}`: max difference
- `c_dev_mean::Matrix{Float64}`: deviation of the channel mean from the mean of all channels (in the same epoch)

# See also

`epoch_stats()`, `describe()`, `summary_stats()`

# Examples

```julia
e = epoch(eeg; ep_len = 10)
s = channel_stats(e)
s.c_var   # channels × epochs
```
"""
function channel_stats(
    obj::NA.NEURO;
    exclude_bad_segments::Bool = _exclude_bad_segments(),
)::@NamedTuple{
    c_mean::Matrix{Float64},
    c_median::Matrix{Float64},
    c_std::Matrix{Float64},
    c_var::Matrix{Float64},
    c_kurt::Matrix{Float64},
    c_skew::Matrix{Float64},
    c_mean_diff::Matrix{Float64},
    c_median_diff::Matrix{Float64},
    c_max_dif::Matrix{Float64},
    c_dev_mean::Matrix{Float64},
}
    ch_n = nchannels(obj)
    ep_n = nepochs(obj)
    x = _seg_data(obj, 1:ch_n, exclude_bad_segments)
    d = _seg_diff(obj, 1:ch_n, exclude_bad_segments)

    c_mean = zeros(ch_n, ep_n)
    c_median = zeros(ch_n, ep_n)
    c_std = zeros(ch_n, ep_n)
    c_var = zeros(ch_n, ep_n)
    c_kurt = zeros(ch_n, ep_n)
    c_skew = zeros(ch_n, ep_n)
    c_mean_diff = zeros(ch_n, ep_n)
    c_median_diff = zeros(ch_n, ep_n)
    c_max_dif = zeros(ch_n, ep_n)
    c_dev_mean = zeros(ch_n, ep_n)

    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        c_mean[ch_idx, ep_idx] = mean(@view(x[ch_idx, :, ep_idx]))
        c_median[ch_idx, ep_idx] = median(@view(x[ch_idx, :, ep_idx]))
        c_std[ch_idx, ep_idx] = std(@view(x[ch_idx, :, ep_idx]))
        c_var[ch_idx, ep_idx] = var(@view(x[ch_idx, :, ep_idx]))
        c_kurt[ch_idx, ep_idx] = kurtosis(@view(x[ch_idx, :, ep_idx]))
        c_skew[ch_idx, ep_idx] = skewness(@view(x[ch_idx, :, ep_idx]))
        c_mean_diff[ch_idx, ep_idx] = mean(@view(d[ch_idx, :, ep_idx]))
        c_median_diff[ch_idx, ep_idx] = median(@view(d[ch_idx, :, ep_idx]))
        c_max_dif[ch_idx, ep_idx] =
            maximum(@view(x[ch_idx, :, ep_idx])) -
            minimum(@view(x[ch_idx, :, ep_idx]))
    end
    # deviation from the mean of all channels in the same epoch
    c_dev_mean .= c_mean .- mean(c_mean; dims = 1)

    return (;
        c_mean,
        c_median,
        c_std,
        c_var,
        c_kurt,
        c_skew,
        c_mean_diff,
        c_median_diff,
        c_max_dif,
        c_dev_mean,
    )
end
