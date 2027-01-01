#!/usr/bin/env julia

# Benchmarks of the main NeuroAnalyzer functions, compared between versions to detect slowdowns.
#
# Usage: julia scripts/neuroanalyzer_benchmark.jl [OLD [NEW]] [options]
#
#   (no arguments)     the last release vs the working copy
#   OLD                OLD vs the working copy
#   OLD NEW            OLD vs NEW
#
# OLD and NEW are git tags, branches or commits; "." is the working copy (with uncommitted changes).
# Comparing a version with itself (e.g. ". .") shows the noise of the measurement.
#
#   --threads=N        number of Julia threads (default: all CPU threads)
#   --filter=REGEX     only the benchmarks with matching names
#   --threshold=X      report changes larger than X times (default: 1.25)
#   --saved            compare the results saved before, without measuring (less reliable: the
#                      versions were not measured at the same time)
#
# Output, in scripts/neuroanalyzer_benchmark/ (files of the same versions are overwritten):
#   <version>_<commit>_t<threads>.toml     results of one version (not with --filter)
#   <old>_vs_<new>_t<threads>.md           comparison
#
# Both versions are loaded in separate processes, which take turns: every benchmark is measured
# alternately in the old and in the new version, so that changes of the CPU frequency, temperature
# and load affect both. Still, do not use the computer during the measurements.
#
# Each version is copied to a temporary folder and has its own environment, with the newest
# dependencies that it allows and the default preferences; the working copy and its Manifest.toml
# are not changed. Both versions read the same data (test files artifact of the working copy).
# Benchmarks that fail in one of the versions (e.g. a function that did not exist yet) are not
# compared.

using Dates
using Pkg
using Printf
using SHA
using Statistics
using TOML

const ROOT = dirname(@__DIR__)
const OUT = joinpath(@__DIR__, "neuroanalyzer_benchmark")

# samples of one benchmark in each version: until TIME_MAX seconds or SAMPLES_MAX samples, at least
# SAMPLES_MIN
const SAMPLES_MIN = 6
const SAMPLES_MAX = 16
const TIME_MAX = 1.0

# load average (per CPU thread) before the measurements above which the results are unreliable
const LOAD_MAX = 0.1

# ------------------------------------------------------------------------------
# benchmarks
#
# Saved results are compared only if the code of the benchmark and SETUP are the same in both files,
# so they may be freely changed. One call should take about 5-300 ms. Use functions that do not modify their arguments (not `epoch!()`).
# The functions must exist in both versions: the old names of the functions replaced in 0.29 (e.g.
# `reference_avg()`) are used until src/deprecated/until_0.30.jl is removed.

const SETUP = quote
    # 24 channels (19 EEG), 256 Hz, 20 min
    eeg = import_edf(EDF)
    load_locs!(eeg; file_name = LOCS)
    # continuous, 1 min
    eeg1 = keep_epoch(epoch(eeg; ep_len = 60); ep = 2)
    # 301, 20 and 2 epochs of 4 s
    ep = epoch(eeg; ep_len = 4)
    ep20 = keep_epoch(ep; ep = 1:20)
    ep2 = keep_epoch(ep; ep = 1:2)
    # 5 channels
    ch5 = ["Fz", "Cz", "Pz", "O1", "O2"]
    hdf = joinpath(TMP, "benchmark.hdf")
    save_neuro(ep; file_name = hdf, overwrite = true)
    # one epoch, one channel
    ep1 = keep_epoch(ep; ep = 2)
    x1 = eeg.data[5, :, 1]
    # random data: groups of subjects (subjects × channels × time points), repeated measures
    # (subjects × conditions × time points), maps (frequencies × time points × epochs)
    rng(n) = NA.Random.Xoshiro(n)
    g1, g2, g3 = (randn(rng(n), 20, 19, 250) for n = 1:3)
    g_rm = randn(rng(4), 20, 3, 4750)
    m1, m2 = randn(rng(5), 60, 250, 40), randn(rng(6), 60, 250, 40)
    # 300 points on a sphere of 90 mm and the potential of a dipole
    u = randn(rng(7), 300, 3)
    u ./= sqrt.(sum(abs2, u; dims = 2))
    dip_locs = NA.DataFrames.DataFrame(
        :loc_x => 90 .* u[:, 1], :loc_y => 90 .* u[:, 2], :loc_z => 90 .* u[:, 3])
    dip_s =
        NA._leadfield([0.02, -0.01, 0.03], u, 0.09, 0.33) * randn(rng(8), 3, 500)
    dip_s, dip_locs = dip_s[1:60, :], dip_locs[1:60, :]
    # triangulated sphere: 20 rings of 40 vertices and 2 poles
    sph_v = reduce(
        vcat,
        [
            [
                70 * sinpi(k / 21) * cospi(j / 20) 70 * sinpi(k / 21) * sinpi(j / 20) 70 * cospi(k / 21)
            ] for k = 1:20 for j = 1:40
        ],
    )
    sph_v = [sph_v; 0 0 70; 0 0 -70]
    sph_f = reduce(
        vcat,
        [
            [
                i i+40 mod1(i + 1, 40)+40*((i-1)÷40);
                mod1(i + 1, 40)+40*((i-1)÷40) i+40 mod1(i + 1, 40)+40*((i-1)÷40)+40
            ] for i = 1:760
        ],
    )
    sph_f = [
        sph_f;
        reduce(vcat, [[801 j mod1(j + 1, 40); 802 mod1(j + 1, 40)+760 j+760] for j = 1:40])
    ]
end

const BENCHMARKS = [
    # io
    "import_edf" => :(import_edf(EDF)),
    "save_neuro" =>
        :(save_neuro(ep20; file_name = joinpath(TMP, "save.hdf"), overwrite = true)),
    "load_neuro" => :(load_neuro(hdf)),
    "import_recording" => :(import_recording(EDF)),
    "export_edf" =>
        :(export_edf(eeg; file_name = joinpath(TMP, "x.edf"), overwrite = true)),
    "export_bv" =>
        :(export_bv(eeg; file_name = joinpath(TMP, "x.vhdr"), overwrite = true)),
    "export_nwb" =>
        :(export_nwb(eeg1; file_name = joinpath(TMP, "x.nwb"), overwrite = true)),
    "export_csv" =>
        :(export_csv(eeg1; file_name = joinpath(TMP, "x.csv"), overwrite = true)),
    # edit
    "epoch" => :(epoch(eeg; ep_len = 4)),
    "keep_channel" => :(keep_channel(eeg; ch = "eeg")),
    "resample 128 Hz" => :(resample(eeg; new_sr = 128)),
    "channel_reject" => :(channel_reject(ep; ch = "eeg")),
    "reorder_channels" => :(reorder_channels(eeg; order = reverse(labels(eeg)))),
    "lrinterpolate_channel" => :(lrinterpolate_channel(ep20; ch = "Cz", ep = 1)),
    # process
    "filter FIR lp" => :(NA.filter(
        eeg; ch = "eeg", fprototype = :fir, ftype = :lp, cutoff = 40, bw = 5)),
    "filter Butterworth hp" => :(NA.filter(
        eeg; ch = "eeg", fprototype = :butterworth, ftype = :hp, cutoff = 0.5,
        order = 4)),
    "reference_avg" => :(reference_avg(eeg)),
    "reference_ce" => :(reference_ce(eeg; ch = "Cz")),
    "normalize zscore" => :(normalize(eeg; ch = "eeg", method = :zscore)),
    "detrend linear" => :(detrend(ep; ch = "eeg", type = :linear)),
    "csd" => :(csd(ep20)),
    "plinterpolate_channel" => :(plinterpolate_channel(ep20; ch = "Cz")),
    "denoise_wien" => :(denoise_wien(ep20; ch = "eeg")),
    "pca_decompose" => :(pca_decompose(ep20; ch = "eeg", n = 5)),
    "ica_decompose" => :(ica_decompose(eeg1; ch = "eeg", n = 5)),
    "average_epochs" => :(average_epochs(ep)),
    "reference_plap weighted" => :(reference_plap(ep; weighted = true, med = true)),
    "detrend loess" => :(detrend(ep20; ch = ch5, type = :loess)),
    "filter_poly" => :(filter_poly(ep; ch = "eeg")),
    "filter_mmed" => :(filter_mmed(ep20; ch = "eeg")),
    "filter_mavg" => :(filter_mavg(eeg; ch = "eeg")),
    "wbp" => :(wbp(ep; ch = "eeg", frq = 10)),
    "fconv" => :(fconv(ep; ch = "eeg", kernel = [0.0, 0.5, 1.0, 0.5, 0.0])),
    "cwd" => :(cwd(
        ep20;
        ch = ch5,
        wt = NA.ContinuousWavelets.wavelet(
            NA.ContinuousWavelets.Morlet(2π);
            β = 2,
        ),
    )),
    "derivative" => :(derivative(ep; ch = "eeg")),
    "bpsplit" => :(bpsplit(eeg; ch = ch5)),
    # analyze
    "psd Welch" => :(psd(ep; ch = "eeg")),
    "psd multitaper" => :(psd(ep20; ch = "eeg", method = :mt)),
    "psd Morlet" => :(psd(ep2; ch = ch5, method = :mw)),
    "band_power" => :(band_power(ep; ch = "eeg", flim = (8, 12))),
    "fooof" => :(fooof(ep20; ch = ch5, flim = (1, 40))),
    "spectrogram STFT" => :(spectrogram(ep20; ch = "eeg")),
    "spectrogram Morlet" => :(spectrogram(ep2; ch = ch5, method = :mw)),
    "spectrogram CWT" => :(spectrogram(ep20; ch = ch5, method = :cwt)),
    "henv" => :(henv(ep20; ch = "eeg")),
    "entropy" => :(entropy(ep20; ch = "eeg")),
    "corm" => :(corm(ep; ch = "eeg")),
    "coherence" => :(coherence(ep20, ep20; ch1 = ch5, ch2 = ch5)),
    "wpli" => :(wpli(ep20; ch = ch5)),
    "ispc" => :(ispc(ep20; ch = ch5)),
    "aecor" => :(aecor(ep20; ch = ch5)),
    "itpc" => :(itpc(ep20; ch = "eeg", t = 1)),
    "granger" => :(granger(ep20; ch = ch5, order = 5)),
    "erds" => :(erds(ep; ch = "eeg", flim = (8, 12), bl = (0, 1))),
    "pac" => :(pac(ep20; ch = ch5, flo = (4, 8), fhi = (30, 45))),
    "granger conditional" => :(granger(ep20; ch = ch5, order = 5, conditional = true)),
    "transfer_entropy" => :(transfer_entropy(ep1; ch = ch5)),
    "wcoherence" => :(wcoherence(ep20, ep20; ch1 = "Fz", ch2 = "Pz")),
    "cph" => :(cph(ep20; ch = "eeg")),
    "cpsd" => :(cpsd(ep20, ep20; ch1 = "eeg", ch2 = "eeg")),
    "plv" => :(plv(ep; ch = "eeg")),
    "iplv" => :(iplv(ep; ch = "eeg")),
    "pli" => :(pli(ep; ch = "eeg")),
    "dpli" => :(dpli(ep; ch = "eeg")),
    "psi" => :(psi(ep; ch = "eeg")),
    "psa" => :(psa(ep; ch = "eeg")),
    "phdiff" => :(phdiff(ep20; ch = "eeg")),
    "mutual_information" => :(mutual_information(ep20; ch = "eeg")),
    "mdiff" => :(mdiff(ep20, ep20; ch1 = "eeg", ch2 = "eeg")),
    "negentropy" => :(negentropy(ep20; ch = "eeg")),
    "approximate_entropy" => :(approximate_entropy(ep20; ch = "eeg")),
    "multiscale_entropy" => :(multiscale_entropy(ep20; ch = "eeg")),
    "hjorth" => :(hjorth(ep; ch = "eeg")),
    "xcor" => :(xcor(ep, ep; ch1 = "eeg", ch2 = "eeg", l = 0.5)),
    "xcov" => :(xcov(ep, ep; ch1 = "eeg", ch2 = "eeg", l = 0.5)),
    "pacor" => :(pacor(ep; ch = "eeg", l = 0.5)),
    "itpc_spec" => :(itpc_spec(ep20; ch = "Cz")),
    "erds_tf" => :(erds_tf(ep20; ch = "Cz", bl = (0, 1), nboot = 30, rng = rng(1))),
    # stats
    "mass_ttest" => :(
        for _ = 1:10
            ;mass_ttest(g1, g2);
        end
    ),
    "mass_anova_rm" => :(mass_anova_rm(g_rm)),
    "cluster_perm t-test" => :(cluster_perm(g1; nperm = 1000, rng = rng(1))),
    "cluster_perm ANOVA" => :(cluster_perm(g1, g2, g3; nperm = 200, rng = rng(1))),
    "cluster_perm rmANOVA" =>
        :(cluster_perm(g_rm; test = :anova_rm, nperm = 200, rng = rng(1))),
    "bootstrap_ci" => :(bootstrap_ci(ep.data[5, :, :]; n1 = 1000, n2 = 100)),
    # utils
    "perm_cmp" => :(perm_cmp(m1, m2; perm_n = 500, rng = rng(1))),
    "info_stats" => :(NA.info(ep, :stats; df = true)),
    "source_space_volume" => :(source_space_volume(
        NA.SURFACE(
            sph_v,
            sph_f,
            Dict{Symbol, Matrix{Float64}}(),
            :ras,
            Dict{Symbol, Any}(),
            String[],
        ); pos = 7)),
    # model
    "dipole_fit" => :(dipole_fit(dip_s, dip_locs)),
    "nibs_model" => :(nibs_model(
        nibs_montage(; anode = "F3", cathode = "Fp2", current = 2);
        points = 70 .* u,
    )),
    # plots (figures are not rendered, except for the small plots of the topographical ones)
    "plot signal" => :(NA.plot(eeg1; ch = "eeg", gui = false)),
    "plot butterfly" =>
        :(NA.plot(eeg1; ch = "eeg", type = :butterfly, gui = false)),
    "plot_psd" => :(plot(psd(ep20; ch = "eeg"); ep = 1, gui = false)),
    "plot_psd topo" => :(
        plot(psd(ep20; ch = ch5); ep = 1, type = :topo, gui = false)
    ),
    "plot_topo" => :(plot(ep20, :topo; ch = "eeg", tpos = 1)),
    # low-level functions called by many others; repeated, if one call is too short to be measured
    "get_channel" => :(
        for _ = 1:1000
            ;get_channel(eeg; ch = "eeg");
        end
    ),
    "_hilbert" => :(
        for i = 1:5
            ;NA._hilbert(x1);
        end
    ),
    "_psd" => :(NA._psd(x1; fs = 256)),
    "_spectrogram" => :(NA._spectrogram(x1; fs = 256)),
    "_normalize" => :(NA._normalize(ep.data; method = :zscore)),
    "_fconv" => :(NA._fconv(ep20.data; kernel = ones(64))),
    "_dot" => :(
        for _ = 1:200
            ;NA._dot(x1, x1);
        end
    ),
    "_plot_stats" => :(NA._plot_stats(x1)),
    "_sample_entropy" => :(NA._sample_entropy(x1[1:100_000], 2, 2.0)),
    "_sph_g" => :(
        for _ = 1:10
            ;NA._sph_g(u, u; m = 4, n = 50);
        end
    ),
    "_interpolate2d" =>
        :(NA._interpolate2d(u[:, 3], u[:, 1], u[:, 2], 200, :tp)),
    "_leadfield" => :(
        for _ = 1:50
            ;NA._leadfield([0.02, -0.01, 0.06], u, 0.09, 0.33);
        end
    ),
    "vsearch" => :(
        for _ = 1:100
            ;vsearch(0.0:10.0:1000.0, eeg.time_pts);
        end
    ),
]

# ------------------------------------------------------------------------------
# worker: a process with one version of NeuroAnalyzer, runs the benchmarks requested by the main
# process (their numbers, one per line) and answers with lines starting with MARK

const MARK = "@@"

# with the full name of the module, as in the results saved before the alias NA was used
code(ex)::String =
    replace(string(Base.remove_linenums!(deepcopy(ex))), r"\bNA\." => "NeuroAnalyzer.")

answer(x::Dict) =
    (println(MARK, replace(sprint(TOML.print, x), '\n' => '\t')); flush(stdout))

function worker(edf::String, locs::String)
    t_load = @elapsed @eval(Main, using NeuroAnalyzer)
    @eval(Main, const NA = NeuroAnalyzer)
    na = Base.invokelatest(getglobal, Main, :NeuroAnalyzer)
    Core.eval(na, :(verbose = false; progress_bar = false))
    mktempdir() do tmp
        Core.eval(Main, :(const EDF = $edf; const LOCS = $locs; const TMP = $tmp))
        t_setup = @elapsed Core.eval(Main, SETUP)
        deps = Dict(
            p.name => string(p.version) for
            p in values(Pkg.dependencies()) if
            p.version !== nothing && p.name != "NeuroAnalyzer"
        )
        answer(Dict("load" => t_load, "setup" => t_setup, "deps" => deps))
        fs = [Core.eval(Main, :(() -> $ex)) for (_, ex) in BENCHMARKS]
        for l in eachline(stdin)
            f = fs[parse(Int, l)]
            # garbage of the previous benchmark is not collected during this one
            GC.gc()
            try
                r = Base.invokelatest(() -> @timed f())
                answer(Dict("time" => r.time, "memory" => r.bytes))
            catch err
                answer(Dict("error" => first(split(sprint(showerror, err), '\n'))))
            end
        end
    end
    return nothing
end

request(p::Base.Process, i::Int) = println(p, i)

function receive(p::Base.Process)::Dict{String, Any}
    while !eof(p)
        l = readline(p)
        startswith(l, MARK) && return TOML.parse(replace(chopprefix(l, MARK), '\t' => '\n'))
    end
    return error("A benchmark process has stopped.")
end

# measure the benchmark i alternately in both processes
function measure(procs::Vector, i::Int)::Vector{Dict{String, Any}}
    # the first calls include the compilation (of the functions not used by previous benchmarks)
    foreach(p -> request(p, i), procs)
    calls = receive.(procs)
    times = [Float64[], Float64[]]
    memory = [Inf, Inf]
    active = [k for k = 1:2 if !haskey(calls[k], "error")]
    # a benchmark that fails in one of the versions is not measured
    while length(active) == 2 && (
        length(times[1]) < SAMPLES_MIN ||
        (length(times[1]) < SAMPLES_MAX && minimum(sum, times) < TIME_MAX)
    )
        # old, new, new, old, ...
        for k in (iseven(length(times[1])) ? (1, 2) : (2, 1))
            request(procs[k], i)
            s = receive(procs[k])
            haskey(s, "error") && error("$(first(BENCHMARKS[i])): $(s["error"])")
            push!(times[k], s["time"])
            memory[k] = min(memory[k], s["memory"])
        end
    end
    return map(1:2) do k
        r = Dict{String, Any}("code" => code(last(BENCHMARKS[i])))
        if haskey(calls[k], "error")
            r["error"] = calls[k]["error"]
        else
            r["first_call"] = calls[k]["time"]
        end
        if length(active) == 2
            r["min"], r["median"] = minimum(times[k]), median(times[k])
            r["samples"], r["memory"] = length(times[k]), memory[k]
        end
        return r
    end
end

# ------------------------------------------------------------------------------
# versions

git(args...)::String = readchomp(`git -C $ROOT $args`)

struct Version
    rev::String         # revision given by the user
    version::String     # version in Project.toml
    commit::String
    dirty::Bool         # the working copy has uncommitted changes of the source code
end

name(v::Version)::String = "$(v.version)_$(v.commit)$(v.dirty ? "-dirty" : "")"

function Version(rev::String)
    if rev == "."
        project = read(joinpath(ROOT, "Project.toml"), String)
        dirty =
            !isempty(
                git("status", "--porcelain", "--", "src", "Project.toml", "Artifacts.toml"),
            )
        commit = git("rev-parse", "HEAD")
    else
        success(`git -C $ROOT rev-parse --quiet --verify $rev^"{commit}"`) ||
            error("Unknown revision: $rev")
        commit = git("rev-parse", "$rev^{commit}")
        project = git("show", "$commit:Project.toml")
        dirty = false
    end
    return Version(rev, TOML.parse(project)["version"], first(commit, 8), dirty)
end

# the newest release tag that is older than the working copy
function last_release()::String
    current = VersionNumber(Version(".").version)
    tags = filter(t -> occursin(r"^v?\d+\.\d+\.\d+$", t), split(git("tag"), '\n'))
    tags = filter(t -> VersionNumber(t) < current, tags)
    isempty(tags) && error("No release tags found.")
    return string(argmax(VersionNumber, tags))
end

# environment with the given version of NeuroAnalyzer, in the folder dir
function prepare(v::Version, dir::String, log::String)::String
    src = mkpath(joinpath(dir, "NeuroAnalyzer"))
    if v.rev == "."
        # tracked and new files, so that the working copy may be edited during the measurements
        for f in split(
            git("ls-files", "-z", "-co", "--exclude-standard"),
            '\0';
            keepempty = false,
        )
            isfile(joinpath(ROOT, f)) || continue
            mkpath(dirname(joinpath(src, f)))
            cp(joinpath(ROOT, f), joinpath(src, f))
        end
    else
        run(pipeline(`git -C $ROOT archive $(v.commit)`, `tar -x -C $src`))
    end
    # the test files of old versions (1.5 GB, not lazy) would be downloaded, but are not used
    file = joinpath(src, "Artifacts.toml")
    if isfile(file)
        artifacts = TOML.parsefile(file)
        filter!(a -> !startswith(first(a), "NeuroAnalyzer_test-files"), artifacts)
        open(io -> TOML.print(io, artifacts), file, "w")
    end
    env = mkpath(joinpath(dir, "env"))
    cmd = "using Pkg; Pkg.develop(; path = ARGS[1]); Pkg.precompile(\"NeuroAnalyzer\")"
    julia = Base.julia_cmd()
    if !success(
        pipeline(
            `$julia --startup-file=no --project=$env -e $cmd $src`;
            stdout = log,
            stderr = log,
        ),
    )
        println(stderr, read(log, String))
        error("NeuroAnalyzer $(name(v)) could not be installed.")
    end
    return env
end

# ------------------------------------------------------------------------------
# comparison

# conditions that must be the same for the results to be comparable
const CONDITIONS = ("cpu", "julia", "threads", "data", "setup_code")

result_file(v::Version, threads::Int)::String = joinpath(OUT, "$(name(v))_t$threads.toml")

ms(t)::String = @sprintf("%.2f", 1000 * t)
mb(b)::String = @sprintf("%.1f", b / 2^20)
ratio(r)::String = @sprintf("%.2f", r)

function compare(old::Dict, new::Dict, threshold::Float64)::String
    io = IOBuffer()
    o, n = old["info"], new["info"]
    println(io, "# NeuroAnalyzer benchmark: $(o["name"]) vs $(n["name"])\n")
    println(io, "- CPU: $(n["cpu"]), Julia $(n["julia"]), threads: $(n["threads"])")
    for c in CONDITIONS
        o[c] == n[c] || println(io, "- WARNING: not comparable, different: $c")
    end
    println(
        io,
        "- measured: ",
        join(unique([o["date"], n["date"]]), ", "),
        "; load average before: ",
        join(unique([o["loadavg"], n["loadavg"]]), ", "),
    )
    busy = max(o["loadavg"], n["loadavg"]) > LOAD_MAX * Sys.CPU_THREADS
    busy && println(
        io,
        "- WARNING: the computer was busy with other programs, the results may be unreliable",
    )
    println(
        io,
        "- time: median of the samples; ratio: new / old; slower or faster: both the median and the minimum changed more than $(threshold) times",
    )
    println(io, "- memory: allocated by one call\n")

    bo, bn = old["benchmarks"], new["benchmarks"]
    rows = NamedTuple[]
    skipped = String[]
    for (name, _) in BENCHMARKS
        (haskey(bo, name) && haskey(bn, name)) || continue
        a, b = bo[name], bn[name]
        if haskey(a, "error") || haskey(b, "error")
            failed = [(o, a), (n, b)]
            for (i, r) in failed
                haskey(r, "error") &&
                    push!(skipped, "$name: failed in $(i["name"]): $(r["error"])")
            end
            continue
        end
        if a["code"] != b["code"]
            push!(skipped, "$name: different code of the benchmark")
            continue
        end
        t, tmin = b["median"] / a["median"], b["min"] / a["min"]
        m = b["memory"] / max(a["memory"], 1)
        change = String[]
        min(t, tmin) > threshold && push!(change, "SLOWER")
        max(t, tmin) < 1 / threshold && push!(change, "faster")
        m > threshold && push!(change, "MORE MEMORY")
        m < 1 / threshold && push!(change, "less memory")
        push!(rows, (; name, a, b, t, tmin, m, change = join(change, ", ")))
    end
    sort!(rows; by = r -> r.t, rev = true)

    table = [[
        "benchmark",
        "old [ms]",
        "new [ms]",
        "ratio",
        "ratio (min)",
        "old [MB]",
        "new [MB]",
        "ratio",
        "change",
    ]]
    for r in rows
        push!(
            table,
            [
                r.name, ms(r.a["median"]), ms(r.b["median"]), ratio(r.t), ratio(r.tmin),
                mb(r.a["memory"]), mb(r.b["memory"]), ratio(r.m), r.change,
            ],
        )
    end
    w = [maximum(length(row[i]) for row in table) for i in eachindex(table[1])]
    left(i) = i == 1 || i == length(w)
    line(row) =
        "| " *
        join(
            [left(i) ? rpad(row[i], w[i]) : lpad(row[i], w[i]) for i in eachindex(w)],
            " | ",
        ) * " |"
    println(io, line(table[1]))
    println(
        io,
        "| ",
        join([left(i) ? "-"^w[i] : "-"^(w[i] - 1) * ":" for i in eachindex(w)], " | "),
        " |",
    )
    foreach(row -> println(io, line(row)), table[2:end])

    if !isempty(rows)
        slower = count(r -> occursin("SLOWER", r.change), rows)
        faster = count(r -> occursin("faster", r.change), rows)
        println(
            io,
            "\n- slower: $slower, faster: $faster, unchanged: $(length(rows) - slower - faster)",
        )
        println(
            io,
            "- geometric mean of the time ratios: ",
            ratio(exp(mean(log(r.t) for r in rows))),
        )
    end
    @printf(io, "- `using NeuroAnalyzer`: %.1f s vs %.1f s\n", old["load"], new["load"])
    # the compilation time depends on what has been compiled before
    if isempty(skipped) && keys(bo) == keys(bn)
        total(b) = sum(r["first_call"] - r["median"] for r in values(b); init = 0.0)
        @printf(io, "- compilation (setup and the first calls): %.1f s vs %.1f s\n",
            old["setup"] + total(bo), new["setup"] + total(bn))
    end

    if !isempty(skipped)
        println(io, "\nNot compared:\n")
        foreach(s -> println(io, "- ", s), skipped)
    end
    deps = [
        "$d $(old["deps"][d]) → $(new["deps"][d])" for
        d in sort(collect(keys(old["deps"]))) if
        haskey(new["deps"], d) && old["deps"][d] != new["deps"][d]
    ]
    isempty(deps) ||
        println(io, "\nDependencies with different versions: ", join(deps, ", "))
    return String(take!(io))
end

# ------------------------------------------------------------------------------

function measure(
    versions::Vector{Version},
    threads::Int,
    filt::String,
)::Vector{Dict{String, Any}}
    # Pkg is used instead of artifact"...", see test/testfiles.jl
    eeg_files = Pkg.Artifacts.ensure_artifact_installed(
        "NeuroAnalyzer_test-files-eeg",
        joinpath(ROOT, "Artifacts.toml"),
    )
    edf = joinpath(eeg_files, "neuroanalyzer-test-files", "eeg", "eeg-test-edf.edf")
    locs = joinpath(ROOT, "locs", "standard-10-20-cap19-elmiko.ced")
    info = Dict{String, Any}(
        "cpu" => strip(first(Sys.cpu_info()).model),
        "julia" => string(VERSION),
        "threads" => threads,
        "data" => bytes2hex(sha256(vcat(read(edf), read(locs)))),
        "setup_code" => code(SETUP),
        "loadavg" => round(Sys.loadavg()[1]; digits = 1),
        "date" => Dates.format(now(), "yyyy-mm-dd HH:MM"),
    )

    return mktempdir() do tmp
        println("Installing: ", join(name.(versions), ", "))
        flush(stdout)
        # installed and loaded in parallel, measured alternately
        envs = asyncmap(1:2) do k
            dir = mkpath(joinpath(tmp, string(k)))
            return prepare(versions[k], dir, joinpath(dir, "install.log"))
        end
        println("Measuring ($threads threads)")
        flush(stdout)
        procs = map(envs) do env
            cmd = `$(Base.julia_cmd()) --startup-file=no --threads=$threads --project=$env $(@__FILE__) --worker $edf $locs`
            return open(pipeline(cmd; stderr = stderr), "r+")
        end
        try
            results = receive.(procs)
            for k = 1:2
                results[k]["benchmarks"] = Dict{String, Any}()
                results[k]["info"] = merge(
                    info,
                    Dict("name" => name(versions[k]), "version" => versions[k].version),
                )
            end
            for (i, (n, _)) in enumerate(BENCHMARKS)
                occursin(Regex(filt), n) || continue
                r = measure(procs, i)
                foreach(k -> results[k]["benchmarks"][n] = r[k], 1:2)
                if all(haskey(x, "median") for x in r)
                    @printf(
                        "  %-24s %10.2f ms %10.2f ms\n",
                        n,
                        (1000 * x["median"] for x in r)...
                    )
                else
                    @printf("  %-24s failed\n", n)
                end
                flush(stdout)
            end
            return results
        finally
            # the processes end when their input is closed
            foreach(p -> close(p.in), procs)
            foreach(wait, procs)
        end
    end
end

function main(args::Vector{String})
    revs = filter(!startswith("--"), args)
    threads, filt, threshold, saved = Sys.CPU_THREADS, "", 1.25, false
    for a in filter(startswith("--"), args)
        if startswith(a, "--threads=")
            threads = parse(Int, split(a, '='; limit = 2)[2])
        elseif startswith(a, "--filter=")
            filt = String(split(a, '='; limit = 2)[2])
        elseif startswith(a, "--threshold=")
            threshold = parse(Float64, split(a, '='; limit = 2)[2])
        elseif a == "--saved"
            saved = true
        else
            error("Unknown option: $a (see the beginning of $(basename(@__FILE__)))")
        end
    end
    length(revs) <= 2 || error("At most two versions can be compared.")
    threshold > 1 || error("--threshold must be > 1.")
    threads >= 1 || error("--threads must be ≥ 1.")
    isempty(filt) || any(occursin(Regex(filt), first(b)) for b in BENCHMARKS) ||
        error("No benchmark matches $filt.")
    isempty(revs) && push!(revs, last_release())
    length(revs) == 1 && push!(revs, ".")
    versions = Version.(revs)

    files = [result_file(v, threads) for v in versions]
    if saved
        for f in files
            isfile(f) || error("No saved results: $f")
        end
        results = TOML.parsefile.(files)
        isempty(filt) ||
            foreach(
                r -> filter!(b -> occursin(Regex(filt), first(b)), r["benchmarks"]),
                results,
            )
    else
        results = measure(versions, threads, filt)
        mkpath(OUT)
        if isempty(filt)
            for (f, r) in zip(files, results)
                open(io -> TOML.print(io, r; sorted = true), f, "w")
            end
        end
    end

    report = compare(results..., threshold)
    suffix = isempty(filt) ? "" : "_filtered"
    file = joinpath(OUT, "$(name(versions[1]))_vs_$(name(versions[2]))_t$threads$suffix.md")
    write(file, report)
    println("\n", report)
    println("written: ", file)
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    if !isempty(ARGS) && first(ARGS) == "--worker"
        worker(ARGS[2:3]...)
    else
        main(ARGS)
    end
end
