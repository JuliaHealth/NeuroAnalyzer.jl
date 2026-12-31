export std

"""
    std(obj)

Calculate standard deviation of a NEURO object (along epochs; for averaged objects the first epoch, the average, is excluded).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object

# Returns

- `s::Matrix{Float64}`
"""
function Statistics.std(obj::NA.NEURO)::Matrix{Float64}
    nepochs(obj) > 1 || throw(ArgumentError("OBJ must have > 1 epoch."))
    # averages: the first epoch is the average
    _is_avg(obj) && nepochs(obj) < 3 &&
        throw(ArgumentError("Averaged OBJ must have ≥ 2 epochs besides the average."))

    if _is_avg(obj)
        s = std(@view(obj.data[:, :, 2:end]); dims = 3)
    else
        s = std(@view(obj.data[:, :, :]); dims = 3)
    end
    s = reshape(s, size(s, 1), size(s, 2))

    return s
end
