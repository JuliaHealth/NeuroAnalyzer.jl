# ------------------------------------------------------------------------------
# BLAS threads
#
# BLAS (OpenBLAS) has its own threads, separate from the threads of Julia:
# - more than 8 threads do not make the matrix operations of NeuroAnalyzer faster, and make the
#   decompositions of small matrices (SVD, eigenvalues) slower: `_blas_init()`
# - matrix operations called from several Julia threads wait for the same BLAS threads and may be
#   many times slower than with a single BLAS thread: `_blas_serial()`
# ------------------------------------------------------------------------------

# number of BLAS threads when the package is loaded: at most this
const _BLAS_THREADS = 8

"""
    _blas_init()

Limit the number of BLAS threads to `_BLAS_THREADS`. A lower number (set before loading the package; worker processes of `Distributed` have 1) is kept, as is any number set with the environment variables of OpenBLAS (`OPENBLAS_NUM_THREADS`, `GOTO_NUM_THREADS`, `OMP_NUM_THREADS`).

# Returns

- `Nothing`
"""
function _blas_init()::Nothing
    any(
        v -> haskey(ENV, v),
        ("OPENBLAS_NUM_THREADS", "GOTO_NUM_THREADS", "OMP_NUM_THREADS"),
    ) &&
        return nothing
    BLAS.get_num_threads() > _BLAS_THREADS && BLAS.set_num_threads(_BLAS_THREADS)
    return nothing
end

# calls of _blas_serial() that are running, and the number of BLAS threads before the first one
const _blas_lock = ReentrantLock()
const _blas_running = Ref(0)
const _blas_before = Ref(1)

"""
    _blas_serial(f)

Call `f()` with a single BLAS thread. For loops with Julia threads (`Threads.@threads`, `Threads.@spawn`) that call matrix products, decompositions or solve linear equations.

The number of BLAS threads is a setting of the whole process: it is restored after the last of the calls that run at the same time (nested, or from several tasks). With one Julia thread nothing is changed.

# Arguments

- `f::Function`: function without arguments (`_blas_serial() do ... end`)

# Returns

- the value returned by `f()`
"""
function _blas_serial(f::Function)
    Threads.nthreads() == 1 && return f()
    lock(_blas_lock) do
        if _blas_running[] == 0
            _blas_before[] = BLAS.get_num_threads()
            BLAS.set_num_threads(1)
        end
        return _blas_running[] += 1
    end
    try
        return f()
    finally
        lock(_blas_lock) do
            _blas_running[] -= 1
            return _blas_running[] == 0 && BLAS.set_num_threads(_blas_before[])
        end
    end
end
