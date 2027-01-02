using DataFrames
using GLM
using GLMakie
using HypothesisTests
using Statistics
using StatsBase

v = [1, 2, 3, 4, 5]
v1 = [1, 2, 3, 4, 5]
v2 = [6, 5, 4, 3, 2]
m = [1.0 2.0 3.0; 4.0 5.0 6.0]
m1 = [1 2 3; 4 5 6]
m2 = [7 6 5; 4 3 2]
a1 = ones(2, 3, 2)
a2 = zeros(2, 3, 2)

@info "Test: zscore()"
@test zscore([1, 2, 3]) == [-1.0, 0.0, 1.0]
@test zscore(1, 2.0, 3) == -0.3333333333333333

@info "Test: infcrit()"
x = 1:10
y = 1:10
df = DataFrame(:x=>x, :y=>y)
m = GLM.lm(@formula(y ~ x), df)
R2, R2adj, aic, bic = infcrit(m)
@test R2 == 1.0
@test R2adj == 1.0
@test aic == GLM.aicc(m) == -644.2952199530463
@test bic == GLM.bic(m) == -647.3874646740642

@info "Test: outlier_detect()"
@test grubbs([1, 2, 3, 4, 5, 6, 100]) == true
@test outlier_detect(ones(10)) == zeros(10)
@test outlier_detect(ones(10); method = :z) == zeros(10)
@test outlier_detect([zeros(20); 100.0]; method = :z) == [zeros(Bool, 20); true]

@info "Test: cor_test()"
_, _, _, _, df, _ = cor_test(ones(5), zeros(5))
@test df == 3

@info "Test: moe()"
@test moe(100) == 0.1
@test moe(rand(100)) == 0.1

@info "Test: rng()"
@test rng(1:5) == 4

@info "Test: mrng()"
@test mrng(1:5) == 3.0

@info "Test: sem()"
@test sem(1:5) ≈ 0.7071067811865476

@info "Test: semd()"
@test NA.semd(1:5) == 0.886004796826744

@info "Test: sem_diff()"
@test sem_diff(1:5, 2:6) == 1.0
# unequal lengths: pooled SD × √(1/n1 + 1/n2)
@test sem_diff(1:5, 1:3) ≈ sqrt((4 * 2.5 + 2 * 1.0) / 6 * (1 / 5 + 1 / 3))

@info "Test: linreg()"
_, _, c, _, _, _, _ = NA.linreg(ones(100), zeros(100))
@test c[1] == 0.0
@test isnan(c[2])

@info "Test: norminv()"
@test norminv(0.5) == 0.0

@info "Test: summary_stats()"
st = summary_stats([1, 2.5, 3, NaN, 4, missing, 5.1])
@test (st.n, st.missing) == (5, 2)
@test st.mean ≈ 3.12 && st.sd ≈ sqrt(2.397) && st.se ≈ sqrt(2.397 / 5)
# t quantile (df = 4, 0.975): 2.776445
@test [st.ci_l, st.ci_u] ≈ 3.12 .+ [-1, 1] .* 2.776445 .* sqrt(2.397 / 5) rtol = 1e-6
@test (st.min, st.Q1, st.median, st.Q3, st.max) == (1.0, 2.5, 3.0, 4.0, 5.1)
x = [1, 2.5, 3, 4, 5.1]
z = (x .- sum(x) / 5) ./ sqrt(2.397 * 4 / 5)
@test st.skewness ≈ sum(z .^ 3) / 5 && st.kurtosis ≈ sum(z .^ 4) / 5 - 3
df = summary_stats([x reverse(x)]; g = ["g1", "g2"], d = 2)
@test names(df) == ["group"; string.(collect(keys(st)))]
@test df.sd ≈ [st.sd, st.sd] && df.Q1 == [2.5, 2.5]
@test x == [1, 2.5, 3, 4, 5.1]
# groups of different sizes
df = summary_stats(x, [x; NaN; 7], rand(12); g = ["g1", "g2", "g3"], d = 2)
@test df.n == [5, 6, 12] && df.missing == [0, 1, 0] && df.sd[1] ≈ st.sd
@test_throws ArgumentError summary_stats(x, x; g = ["g1"])

@info "Test: cimd()"
@test cimd(collect(1:100)) == (40.0, 61.0)

@info "Test: cir()"
@test cir(r = 0.5, n = 50) == (0.2574878607682835, 0.6832563020988138)
@test cir(r = -0.5, n = 50) == (-0.6832563020988138, -0.2574878607682835)
@test cir([1, 2, 3, 4], [1, 2, 3.1, 4]) == (0.9660280689153002, 0.9999863933445201)

@info "Test: p2z()"
@test p2z(0.05, twotailed = false) == 1.6448536269514717
@test p2z(0.05, twotailed = true) == 1.9599639845400576

@info "Test: distance()"
@test NA.distance((0, 0), (1, 1)) == 1.4142135623730951
@test NA.distance((0, 0, 0), (1, 2, 2)) == 3.0

@info "Test: count_thresh()"
m = [1 4 7; 2 5 8; 3 6 9]
@test count_thresh(m, t = 4, t_type = :eq) == (x_t = [0 1 0; 0 0 0; 0 0 0], n = 1)
@test count_thresh(m, t = 4, t_type = :g) == (x_t = [0 0 1; 0 1 1; 0 1 1], n = 5)
@test count_thresh(m, t = 4, t_type = :geq) == (x_t = [0 1 1; 0 1 1; 0 1 1], n = 6)
@test count_thresh(m, t = 4, t_type = :l) == (x_t = [1 0 0; 1 0 0; 1 0 0], n = 3)
@test count_thresh(m, t = 4, t_type = :leq) == (x_t = [1 1 0; 1 0 0; 1 0 0], n = 4)

@info "Test: crit_z()"
@test crit_z(0.05, twotailed = false) == 1.6448536269514717
@test crit_z(0.05, twotailed = true) == 1.9599639845400576

@info "Test: crit_t()"
@test crit_t(20, 0.05, twotailed = false) == 1.7247182429207868
@test crit_t(20, 0.05, twotailed = true) == 2.0859634472658644

@info "Test: z2p()"
@test z2p(1.0) == 0.15865525393145702

@info "Test: bootstrap_ci()"
x = rand(10, 100)
s1, s2, s3 = bootstrap_ci(x)
@test length(s1) == 10
@test length(s2) == 10
@test length(s3) == 10

@info "Test: bootstrap_stat()"
x = rand(10, 100)
s = bootstrap_stat(x; f = "abs(maximum(obj))")
@test length(s) == 3000
s = bootstrap_stat(x; n1 = 100, f = v -> abs(maximum(v)))
@test length(s) == 100 && all(s .> 0)

@info "Test: cip()"
@test cip(0.5, 10) == (0.19010248384771866, 0.8098975161522813)

@info "Test: cl2z()"
@test cl2z(0.95) == 1.9599639845400576

@info "Test: permute()"
s = NA.permute(rand(5), 10)
@test size(s) == (10, 5)
s = NA.permute(rand(4, 8), 10)
@test size(s) == (10, 4, 8)
s = NA.permute(rand(2, 4, 8), 10)
@test size(s) == (10, 2, 4, 8)

@info "Test: r2f()"
@test rfz(0.201) == 0.20377443815685448

@info "Test: r1r2_zscore()"
@test r1r2_zscore(r1 = 0.3, r2 = 0.6, n1 = 50, n2 = 50) == -1.8597036746544668

@info "Test: varp()"
@test varp(0.5, 10) == 0.025

@info "Test: varc()"
@test varc([0, 1, 2, 3], [2, 8, 27, 45]) == 0.589129780186691

@info "Test: stdp()"
@test stdp(0.5, 10) == 0.15811388300841897

@info "Test: stdc()"
@test stdc([0, 1, 2, 3], [2, 8, 27, 45]) == 0.7675479009069669

@info "Test: sep()"
@test sep(0.5, 10) == 0.15811388300841897

@info "Test: sep_diff()"
@test sep_diff(0.5, 0.6, 10, 15) == 0.2024845673131659

@info "Test: sen()"
@test sen(25) == 5

@info "Test: sen_diff()"
@test sen_diff(10, 15) == 5

@info "Test: rmna()"
@test NA.rmna([1, NaN, 2.0, missing]) == [1.0, 2.0]

@info "Test: cim()"
@test cim([1, 2, 3, 4], d = :t) == (0.4457397432394794, 4.554260256760521)
@test cim([1, 2, 3, 4], d = :z) == (1.2348486881183376, 3.765151311881662)
# one-sided: lower / upper confidence bound with the one-tailed critical value
e1 = crit_t(3, 0.05; twotailed = false) * sem([1, 2, 3, 4])
@test cim([1, 2, 3, 4]; twotailed = false) == (2.5 - e1, Inf)
@test cim([1, 2, 3, 4]; twotailed = false, tail = :upper) == (-Inf, 2.5 + e1)
@test_throws ArgumentError cim([1, 2, 3, 4]; twotailed = false, tail = :both)

@info "Test: t2p()"
@test t2p(2, df = 2, twotailed = true) == 0.18350341907227394

@info "Test: chi2p()"
@test chi2p(2, df = 2) == 0.36787944117144233

@info "Test: f2p()"
@test f2p(2, df1 = 4, df2 = 3) == 0.2978022709324748

@info "Test: crit_chi()"
@test crit_chi(10) == 3.94029913611906

@info "Test: cis()"
@test cis([1, 2, 3, 4]) == (0.7313348599303633, 4.813533834942627)
# Base.cis() for numbers is unchanged
@test cis(0.0) == 1.0 + 0.0im

@info "Test: civ()"
@test civ([1, 2, 3, 4]) == (0.5348506773493641, 23.17010798013747)
@test cis([1, 2, 3, 4]) == sqrt.(civ([1, 2, 3, 4]))

@info "Test: p2o()"
@test p2o(0.5) == 1.0

@info "Test: o2p()"
@test o2p(1.0) == 0.5

@info "Test: pcacomp()"
m = rand(4, 5)
p = pcacomp(m)
@test size(p.pc, 1) == 4 && 1 <= size(p.pc, 2) <= 4
df = DataFrame(m, :auto)
p = pcacomp(df, names(df))
@test size(p.pc, 1) == 4 && 1 <= size(p.pc, 2) <= 4

@info "Test: plot_pca()"
@test plot_pca(df, names(df)) isa GLMakie.Figure

@info "Test: plot_scree()"
@test plot_scree(df, names(df)) isa GLMakie.Figure

@info "Test: npca()"
@test npca(m, type = :var, value = 0.9) <= size(m, 2)
@test npca(m, type = :eig, value = 1) <= size(m, 2)

@info "Test: arf()"
df = DataFrame(:sex=>["F", "M", "F", "M", "F"], :group=>[1, 2, 1, 2, 2])
@test arf(df, :sex) == [3.0 2.0 5.0; 0.6 0.4 1.0; 60.0 40.0 100.0]
@test arf(df, :group) == [2.0 3.0 5.0; 0.4 0.6 1.0; 40.0 60.0 100.0]

##
## values: SciPy 1.17 references (scipy.stats) and formulas
##

@info "Test: cor_test() values"
x = [1.0, 2, 3, 4, 5, 6, 7, 8]
y = [2.0, 1, 4, 3, 7, 8, 6, 9]
# scipy.stats.pearsonr: r, p, 95% CI (Fisher z); t = r √(df / (1 - r²))
ct = cor_test(x, y)
@test ct.r ≈ 0.8964214570007951
@test ct.p ≈ 0.002566766096253243 rtol = 1e-6
@test collect(ct.rc) ≈ [0.520608645286509, 0.9812527738012913] rtol = 1e-6
@test ct.ts[1] ≈ 4.95433694306862
@test ct.df == 6
@test_throws ArgumentError cor_test(x, y[1:7])
@test_throws ArgumentError cor_test(x[1:3], y[1:3])

@info "Test: linreg() values"
# scipy.stats.linregress
lr = NA.linreg(x, y)
@test lr.c ≈ [0.17857142857142883, 1.0714285714285714]
@test lr.se ≈ [1.0920632036729039, 0.21626073957839226]
@test lr.R2 ≈ 0.8035714285714286
@test lr.R2adj ≈ 0.7708333333333334
@test lr.lf ≈ lr.c[1] .+ lr.c[2] .* x
@test_throws ArgumentError NA.linreg(x, y[1:7])

@info "Test: rfz() / r1r2_zscore() values"
@test rfz(0.5) ≈ atanh(0.5)
@test isfinite(rfz(1.0)) && rfz(1.0) > 10
@test r1r2_zscore(r1 = 0.5, r2 = 0.5, n1 = 20, n2 = 30) == 0.0
@test_throws ArgumentError rfz(1.5)
@test_throws ArgumentError r1r2_zscore(r1 = 0.3, r2 = 0.6, n1 = 3, n2 = 50)

@info "Test: ses() / sek() / semd() values"
# SE of skewness and kurtosis, n = 10: 0.687, 1.334 (standard tables)
@test ses(10) ≈ 0.6870429186215167
@test sek(10) ≈ 1.334248769989982
@test ses(collect(1:10)) == ses(10)
@test sek(collect(1:10)) == sek(10)
# SEK = 2 SES √((n² - 1) / ((n - 3)(n + 5)))
@test sek(25) ≈ 2 * ses(25) * sqrt((25^2 - 1) / (22 * 30))
@test_throws ArgumentError ses(2)
@test_throws ArgumentError sek(3)
@test_throws ArgumentError ses([1.0, 2.0])
@test NA.semd(x) ≈ 1.253 * std(x) / sqrt(8)
@test sep(0.2, 100) ≈ 0.04
@test sen_diff(9, 16) == 5.0
@test_throws ArgumentError sep(1.2, 10)

@info "Test: cmp_stat()"
d = collect(1.0:10.0)
@test cmp_stat(d, 7.5) == 0.3
@test cmp_stat(d, 7.5; type = :l) == 0.7
@test cmp_stat(d, 0.0) == 1.0
@test_throws ArgumentError cmp_stat(d, 1.0; type = :x)
@test_throws ArgumentError cmp_stat(Float64[], 1.0)

@info "Test: outlier_detect() / grubbs() values"
x = [1.0, 2, 3, 4, 5, 6, 30]
# G = (max - mean) / SD = 2.2355 > critical 2.0200 (two-sided, α = 0.05, n = 7)
@test grubbs(x)
@test grubbs(x; t = 1)
@test !grubbs(x; t = -1)
@test !grubbs([1.0, 2, 3, 4, 5, 6, 7])
@test_throws ArgumentError grubbs(x[1:6])
@test_throws ArgumentError grubbs(x; t = 2)
@test outlier_detect(x; method = :iqr) == [false, false, false, false, false, false, true]
@test outlier_detect(x; method = :g) == [false, false, false, false, false, false, true]
@test outlier_detect(vcat(-30.0, x[1:6]); method = :g) ==
      [true, false, false, false, false, false, false]
@test_throws ArgumentError outlier_detect(x[1:5]; method = :g)
@test_throws ArgumentError outlier_detect(x; method = :x)

@info "Test: pcacomp() / npca() values"
m = [
    2.5 2.4 1.0;
    0.5 0.7 2.1;
    2.2 2.9 0.3;
    1.9 2.2 1.7;
    3.1 3.0 0.2;
    2.3 2.7 1.1;
    2.0 1.6 1.9;
    1.0 1.1 2.6
]
# eigenvalues of the correlation matrix (numpy.linalg.eigvalsh of the covariance of z-scored data)
p = pcacomp(m)
@test p.pc_model.prinvars ≈ [2.7704108324518177, 0.1721504588627501, 0.05743870868543334]
@test p.pcv ≈ [92.34702774839388, 5.7383486287583345, 1.914623622847777]
@test size(p.pc) == (8, 3)
# PC scores are uncorrelated, with variances = eigenvalues
@test abs(cor(p.pc[!, :PC1], p.pc[!, :PC2])) < 1e-10
@test var(p.pc[!, :PC1]) ≈ 2.7704108324518177
p = pcacomp(m; n = 1)
@test size(p.pc) == (8, 1)
@test_throws ArgumentError pcacomp(m; n = 4)
@test_throws ArgumentError pcacomp(m[1:1, :])
@test npca(m; type = :var, value = 0.9) == 1
@test npca(m; type = :var, value = 0.95) == 2
@test npca(m; type = :eig, value = 1) == 1
@test_throws ArgumentError npca(m; type = :var, value = 2)
@test_throws ArgumentError npca(m; type = :x, value = 1)
df = DataFrame(m, ["a", "b", "c"])
@test pcacomp(df, ["a", "b", "c"]).pcv ≈ pcacomp(m).pcv
@test_throws ArgumentError pcacomp(df, ["a", "x"])
mz = copy(m)
NA._zstd_columns!(mz)
@test vec(mean(mz; dims = 1)) ≈ zeros(3) atol = 1e-12
@test vec(std(mz; dims = 1)) ≈ ones(3)
mz = [1.0 2.0; 1.0 3.0]
NA._zstd_columns!(mz)
@test mz[:, 1] == [0.0, 0.0]
@test NA._fit_pca(m, 2, false) isa NA.MultivariateStats.PCA

@info "Test: bootstrap_ci() / bootstrap_stat() values"
# the bootstrap CI of the mean of a constant signal is the constant; noise: the CI contains the mean
s = repeat([1.0, 2.0, 3.0], 1, 50)
gm, ll, ul = bootstrap_ci(s; n1 = 100, n2 = 20)
@test gm ≈ [1.0, 2.0, 3.0] && ll ≈ gm && ul ≈ gm
s = randn(NA.Random.MersenneTwister(1), 5, 200) .+ 3
gm, ll, ul = bootstrap_ci(s; n1 = 500, n2 = 200)
@test all(ll .< gm .< ul)
@test all(abs.(gm .- 3) .< 0.3)
# width ≈ 2 × 1.96 × SD / √n2
@test all(abs.((ul .- ll) .- 2 * 1.96 / sqrt(200)) .< 0.1)
# default n2 = number of epochs (here 200): the same CI width
gm, ll, ul = bootstrap_ci(s; n1 = 500)
@test all(abs.((ul .- ll) .- 2 * 1.96 / sqrt(200)) .< 0.1)
s_rng = randn(NA.Random.Xoshiro(5), 4, 20)
@test bootstrap_ci(s_rng; n1 = 50, rng = NA.Random.Xoshiro(1)) ==
      bootstrap_ci(s_rng; n1 = 50, rng = NA.Random.Xoshiro(1))
@test bootstrap_ci(s_rng; n1 = 50, rng = NA.Random.Xoshiro(1)) !=
      bootstrap_ci(s_rng; n1 = 50, rng = NA.Random.Xoshiro(2))
@test bootstrap_stat(s_rng; n1 = 50, f = maximum, rng = NA.Random.Xoshiro(1)) ==
      bootstrap_stat(s_rng; n1 = 50, f = maximum, rng = NA.Random.Xoshiro(1))
@test_throws ArgumentError bootstrap_ci(s; cl = 1.5)
@test_throws ArgumentError bootstrap_ci(s; n1 = 0)
@test all(
    bootstrap_stat(repeat([1.0, -4.0], 1, 10); n1 = 20, n2 = 5, f = v -> maximum(abs, v)) .==
    4.0,
)
@test_throws ArgumentError bootstrap_stat(s; f = "undefined_fn(obj)")
bm = NA._bootstrap_means(repeat([1.0, 2.0], 1, 4), 5, 3)
@test bm ≈ repeat([1.0 2.0], 5)

@info "Test: permute() values"
# cyclic shifts: every row is a rotation of the input
s = collect(1.0:5.0)
pm = NA.permute(s, 20)
@test all(any(circshift(s, k) == pm[i, :] for k = 1:4) for i = 1:20)
pm = NA.permute([1.0 2 3; 4 5 6], 5)
@test all(sort(pm[i, 2, :]) == [4.0, 5, 6] for i = 1:5)
for dims_rng in ((20,), (3, 20), (3, 20, 4))
    local x_rng = reshape(collect(1.0:prod(dims_rng)), dims_rng)
    @test NA.permute(x_rng, 10; rng = NA.Random.Xoshiro(1)) ==
          NA.permute(x_rng, 10; rng = NA.Random.Xoshiro(1))
    @test NA.permute(x_rng, 10; rng = NA.Random.Xoshiro(1)) !=
          NA.permute(x_rng, 10; rng = NA.Random.Xoshiro(2))
end
@test_throws ArgumentError NA.permute([1.0], 5)
@test_throws ArgumentError NA.permute(s, 0)

@info "Test: cimd() values"
# order statistics: ranks n/2 ∓ 1.96 √n / 2 (n = 100 → 40, 61)
x = collect(1.0:100.0)
@test NA._cimd_sorted(x, 0.95) == (40.0, 61.0)
@test NA._cimd_sorted(x, 0.99) == (37.0, 64.0)

@info "Test: summary_stats() helpers"
st = NA._summary_stats([1.0, 2.0, 3.0], 4)
@test st.n == 3 && st.missing == 1 && st.mean == 2.0 && st.sd == 1.0 && st.median == 2.0
st = NA._summary_stats([5.0], 1)
@test st.mean == st.Q1 == st.max == 5 && all(isnan, (st.sd, st.se, st.ci_l, st.skewness))
# a constant has no shape of the distribution; NaN: no statistics
@test NA._descriptives!(ones(3)).sd == 0 && isnan(NA._descriptives!(ones(3)).kurtosis)
@test all(isnan, NA._descriptives!([1.0, NaN])) && all(isnan, NA._descriptives!(Float64[]))
gd = [[1.0, 2.0, 3.0], [4.0, 6.0]]
df = NA._build_summary_df(idx -> (gd[idx], length(gd[idx])), ["a", "b"])
@test df[!, :group] == ["a", "b"]
@test df[!, :mean] == [2.0, 5.0]
@test df[!, :n] == [3, 2]
@test_throws ArgumentError NA._build_summary_df(idx -> (Float64[], 1), ["a"])
out = mktemp() do path, io
    redirect_stdout(io) do
        return NA._print_summary_table(["a", "b"], df, 2)
    end
    flush(io)
    return read(path, String)
end
@test occursin("median", out) && occursin("5.00", out) && occursin("95% CI: lower", out)

@info "Test: make_table()"
out = mktemp() do path, io
    redirect_stdout(io) do
        return make_table(; header = ["Group" "A" "B"], data = Any["var1" 1 2.5; "var2" 3.25 4])
    end
    flush(io)
    return read(path, String)
end
@test occursin("Group", out) && occursin("2.500", out) && occursin("3.250", out)
# integers are shown without decimals
@test occursin(" 1 ", out)
@test_throws ArgumentError make_table(header = ["A" "B"], data = Any[1 2 3])

@info "Test: misc values"
@test zscore(5, 3, 2) == 1.0
@test moe(400) == 0.05
@test rng([3.0, -1.0, 7.0]) == 8.0
@test mrng([3.0, -1.0, 7.0]) == 3.0
@test p2o(0.75) == 3.0
@test o2p(3.0) == 0.75
@test norminv(0.975) ≈ 1.959963984540054
@test z2p(1.959963984540054; twotailed = true) ≈ 0.05
@test p2z(z2p(1.3)) ≈ 1.3 || p2z(z2p(1.3); twotailed = false) ≈ 1.3
@test distance((1, 2, 3), (1, 2, 3)) == 0.0

@info "Test: p_adjust() / mass_ttest() / mass_anova() / mass_anova_rm() / mass_perm()"
using HypothesisTests
using Random
rng = Xoshiro(1)
x = randn(rng, 12, 3, 5) .+ 0.5;
y = randn(rng, 10, 3, 5)
r = mass_ttest(x)
@test r.p[2, 3] ≈ pvalue(OneSampleTTest(x[:, 2, 3]))
r = mass_ttest(x, y)
@test r.p[1, 4] ≈ pvalue(EqualVarianceTTest(x[:, 1, 4], y[:, 1, 4]))
r = mass_ttest(x, y; equal_var = false)
@test r.p[1, 4] ≈ pvalue(UnequalVarianceTTest(x[:, 1, 4], y[:, 1, 4]))
r = mass_ttest(x[1:10, :, :], y; paired = true, tail = :right)
@test r.p[3, 1] ≈ pvalue(OneSampleTTest(x[1:10, 3, 1] .- y[:, 3, 1]); tail = :right)
z = randn(rng, 8, 3, 5)
a = mass_anova(x, y, z)
@test a.p[2, 2] ≈ pvalue(OneWayANOVATest(x[:, 2, 2], y[:, 2, 2], z[:, 2, 2]))
# NaN dropped
x2 = copy(x);
x2[1, 1, 1] = NaN
@test mass_ttest(x2).p[1, 1] ≈ pvalue(OneSampleTTest(x[2:end, 1, 1]))
@test mass_ttest(x2).df[1, 1] == 10 && mass_ttest(x2).df[1, 2] == 11
# RM ANOVA vs manual (k=2 equals paired t^2)
X = cat(reshape(x[1:10, :, :], 10, 1, 3, 5), reshape(y, 10, 1, 3, 5); dims = 2)
r_rm = mass_anova_rm(X)
pt = mass_ttest(x[1:10, :, :], y; paired = true)
@test r_rm.f ≈ pt.t .^ 2 && r_rm.p ≈ pt.p
# p_adjust vs R: p.adjust(c(0.01,0.02,0.03,0.04,0.05), "BH"/"holm"/"bonferroni"/"BY")
p = [0.01, 0.02, 0.03, 0.04, 0.05]
@test p_adjust(p) ≈ fill(0.05, 5)
@test p_adjust(p; method = :holm) ≈ [0.05, 0.08, 0.09, 0.09, 0.09]
@test p_adjust(p; method = :bonferroni) ≈ [0.05, 0.1, 0.15, 0.2, 0.25]
@test p_adjust(p; method = :by) ≈ fill(0.05 * sum(1 ./ (1:5)), 5)
@test isnan(p_adjust([0.1, NaN])[2])
# two-stage Benjamini-Krieger-Yekutieli: p-values of Benjamini & Hochberg 1995,
# at 0.05: 4 tests rejected by Benjamini-Hochberg, 8 by the two-stage procedure
p_bh = [0.0001, 0.0004, 0.0019, 0.0095, 0.0201, 0.0278, 0.0298, 0.0344, 0.0459,
    0.3240, 0.4262, 0.5719, 0.6528, 0.7590, 1.0]
@test count(<(0.05), p_adjust(p_bh)) == 4
@test findall(<(0.05), p_adjust(p_bh; method = :bky)) == 1:8
# adjusted p-values vs the two stages of the procedure at many levels
function bky_reject(p, q)
    m = length(p)
    s = sort(p)
    nrej(l) = something(findlast(k -> s[k] <= k / m * l, 1:m), 0)
    q1 = q / (1 + q)
    r1 = nrej(q1)
    r1 == 0 && return falses(m)
    r1 == m && return trues(m)
    r2 = nrej(q1 * m / (m - r1))
    return p .<= s[r2]
end
let rng = Xoshiro(1)
    for m in (1, 2, 7, 40), ef in (0, 2, 8), dg in (2, 12)
        # dg = 2: ties, zeros
        pv = round.(rand(rng, m) .^ (1 + ef); digits = dg)
        pa = p_adjust(pv; method = :bky)
        @test all(0 .<= pa .<= 1)
        @test all(q -> (pa .<= q) == bky_reject(pv, q), 0.00137:0.00731:0.99)
    end
end
# shape and NaN are kept
pv = [0.001 NaN 0.03; 0.5 0.002 0.04]
pa = p_adjust(pv; method = :bky)
@test size(pa) == (2, 3) && isnan(pa[1, 2])
@test pa[.!isnan.(pv)] ≈ p_adjust(pv[.!isnan.(pv)]; method = :bky)
@test p_adjust(zeros(3); method = :bky) == zeros(3)
@test p_adjust(ones(3); method = :bky) == ones(3)
# mass_perm: effect in channel 2, time 20:30
n, nch, nt = 15, 4, 50
d = randn(rng, n, nch, nt);
d[:, 2, 20:30] .+= 1.2
c = mass_perm(d; nperm = 500, rng = Xoshiro(2))
@test c.clusters.p[1] < 0.01 && c.clusters.sign[1] == 1
@test all(c.mask[2, 22:28]) && !any(c.mask[[1, 3, 4], :])
# channel adjacency joins channels
d[:, 3, 20:30] .+= 1.2
adj = falses(4, 4);
adj[2, 3] = adj[3, 2] = true
c1 = mass_perm(d; nperm = 200, rng = Xoshiro(2))
c2 = mass_perm(d; nperm = 200, rng = Xoshiro(2), ch_adj = adj)
@test c2.clusters.size[1] > c1.clusters.size[1]
# reproducible, independent of threads
@test mass_perm(d; nperm = 50, rng = Xoshiro(3)).null ==
      mass_perm(d; nperm = 50, rng = Xoshiro(3)).null
# two-sample, anova, anova_rm
e = randn(rng, 12, nch, nt);
e[:, 1, 10:20] .-= 1.5
f = randn(rng, 12, nch, nt)
c = mass_perm(e, f; nperm = 300, rng = Xoshiro(4))
@test c.clusters.sign[1] == -1 && c.clusters.p[1] < 0.05
c = mass_perm(e, f; paired = true, nperm = 300, rng = Xoshiro(4));
@test c.clusters.p[1] < 0.05
c = mass_perm(e, f, randn(rng, 12, nch, nt); nperm = 300, rng = Xoshiro(4));
@test c.clusters.p[1] < 0.05
R = cat(
    reshape(e, 12, 1, nch, nt),
    reshape(f, 12, 1, nch, nt),
    reshape(randn(rng, 12, nch, nt), 12, 1, nch, nt);
    dims = 2,
)
c = mass_perm(R; test = :anova_rm, nperm = 300, rng = Xoshiro(4));
@test c.clusters.p[1] < 0.05
# 1-D points (time only)
c = mass_perm(d[:, 2, :]; nperm = 200, rng = Xoshiro(5));
@test c.clusters.p[1] < 0.05
# family-wise error rate under the null hypothesis (nominal 0.05)
fp = 0
for s = 1:100
    dn = randn(Xoshiro(100 + s), 12, 3, 40)
    global fp += any(mass_perm(dn; nperm = 100, rng = Xoshiro(s)).mask)
end
@test fp / 100 <= 0.1
@test_throws ArgumentError mass_perm(d; test = :anova)
@test_throws ArgumentError mass_perm(d, d; tail = :right, test = :anova)
@test_throws ArgumentError mass_perm(d; ch_adj = falses(3, 3))
@test_throws ArgumentError mass_ttest(x, y; paired = true)
@test_throws ArgumentError p_adjust([0.5, 2.0])
@test_throws ArgumentError p_adjust(p; method = :xyz)

@info "Test: mass_anova_mixed(), mass_perm(; test = :anova_mixed)"
# 3 groups (5, 7, 6 subjects) × 3 visits; reference: R afex::aov_ez(type = 3),
# correction = "none" and "GG"
mx_g1 = [0.36 -0.16 2.77; 0.31 2.12 2.87; 1.07 3.39 2.77; -2.04 1.8 1.13; 1.73 2.11 2.38]
mx_g2 =
    [3.2 3.39 2.23; 2.06 2.86 2.45; 1.44 3.28 2.72; 1.83 1.41 3.27; 1.05 3.11 3.67;
        1.08 2.93 3.69; 0.1 2.08 3.38]
mx_g3 =
    [2.17 2.19 1.68; 0.61 3.67 4.72; -0.01 2.1 1.9; 3.76 4.99 4.83; 0.85 -0.65 3.12;
        3.73 2.53 1.84]
mx_r = mass_anova_mixed(mx_g1, mx_g2, mx_g3; sphericity = :none)
@test all(mx_r.within.eps .== 1)
@test mx_r.between.f[] ≈ 2.04631614 && mx_r.between.p[] ≈ 0.16375361
@test mx_r.within.f[] ≈ 10.29660365 && mx_r.within.p[] ≈ 0.00039394504
@test mx_r.interaction.f[] ≈ 0.36898200 && mx_r.interaction.p[] ≈ 0.82879516
@test (mx_r.between.df1[], mx_r.between.df2[]) == (2, 15)
@test (mx_r.within.df1[], mx_r.within.df2[]) == (2, 30)
@test (mx_r.interaction.df1[], mx_r.interaction.df2[]) == (4, 30)
mx_r = mass_anova_mixed(mx_g1, mx_g2, mx_g3)
@test mx_r.within.eps[] ≈ 0.9767354392 && mx_r.interaction.eps[] ≈ 0.9767354392
@test mx_r.within.df1[] ≈ 1.953470878 && mx_r.within.df2[] ≈ 29.30206318
@test mx_r.within.p[] ≈ 0.0004460364912 && mx_r.interaction.p[] ≈ 0.8246285962
@test mx_r.between.eps[] == 1 && mx_r.between.p[] ≈ 0.16375361
# HF ε > 1 is set to 1
@test mass_anova_mixed(mx_g1, mx_g2, mx_g3; sphericity = :hf).within.eps[] == 1
# sphericity violated (variance increasing over 4 visits); reference: afex
# summary()$pval.adjustments (GG eps, Pr(>F[GG]), HF eps, Pr(>F[HF]))
mx_h1 =
    [1.59 1.32 1.64 -3.18; 0.3 -0.28 1.35 18.87; 3.57 7.81 3.54 17.83;
        0.07 0.6 1.94 10.67]
mx_h2 =
    [2.05 5.53 -4.87 13.62; 1.44 2.86 -3.42 0.58; 0.35 0.44 0.22 -1.63;
        0.94 -2.69 0.2 4.56; 1.02 1.41 -4.1 0.69]
mx_h3 =
    [1.45 2.27 1.62 9.95; 0.23 1.78 10.11 8.43; -0.59 2.38 2.84 -3.82;
        0.74 2.61 5.24 5.53]
mx_r = mass_anova_mixed(mx_h1, mx_h2, mx_h3)
@test mx_r.within.eps[] ≈ 0.4982294133 && mx_r.within.p[] ≈ 0.02887398555
@test mx_r.interaction.p[] ≈ 0.2258670217
mx_r = mass_anova_mixed(mx_h1, mx_h2, mx_h3; sphericity = :hf)
@test mx_r.within.eps[] ≈ 0.5659824138 && mx_r.within.p[] ≈ 0.02331020055
@test mx_r.interaction.p[] ≈ 0.2181373757
# one-way repeated measures of all 13 subjects
mx_q = mass_anova_rm(vcat(mx_h1, mx_h2, mx_h3))
@test mx_q.f[] ≈ 4.394525339 && mx_q.eps[] ≈ 0.5733661804 && mx_q.p[] ≈ 0.03035623868
@test mx_q.df1[] ≈ 3 * 0.5733661804 && mx_q.df2[] ≈ 36 * 0.5733661804
mx_q = mass_anova_rm(vcat(mx_h1, mx_h2, mx_h3); sphericity = :hf)
@test mx_q.eps[] ≈ 0.6602294493 && mx_q.p[] ≈ 0.02405742949
@test mass_anova_rm(vcat(mx_h1, mx_h2, mx_h3); sphericity = :none).df1[] == 3
# ε of every point (NaN: subject left out), 1 / (k − 1) ≤ ε ≤ 1
mx_x = randn(Xoshiro(16), 9, 4, 2, 5)
mx_x[:, 4, :, :] .*= 4
mx_x[1, 2, 2, 3] = NaN
mx_q = mass_anova_rm(mx_x)
@test size(mx_q.eps) == (2, 5) && all(1 / 3 .<= mx_q.eps .<= 1)
@test mx_q.eps[2, 3] ≈ mass_anova_rm(mx_x[2:end, :, 2, 3]).eps[]
@test mx_q.eps[1, 1] ≈ mass_anova_rm(mx_x[:, :, 1, 1]).eps[]
@test all(mass_anova_rm(mx_x[:, 1:2, :, :]).eps .== 1)
@test_throws ArgumentError mass_anova_rm(mx_x; sphericity = :xyz)
@test_throws ArgumentError mass_anova_mixed(mx_h1, mx_h2; sphericity = :xyz)
# 2 groups × 2 visits: interaction = t-test of the differences, group = t-test of the
# means of the subjects
mx_a, mx_b = mx_g1[:, [1, 3]], mx_g2[:, [1, 3]]
mx_r = mass_anova_mixed(mx_a, mx_b)
@test mx_r.between.f[] ≈ 5.64256049 && mx_r.within.f[] ≈ 22.80899913 &&
      mx_r.interaction.f[] ≈ 0.57880523
@test mx_r.interaction.f[] ≈
      mass_ttest(mx_a[:, 1] .- mx_a[:, 2], mx_b[:, 1] .- mx_b[:, 2]).t[]^2
@test mx_r.between.f[] ≈
      mass_ttest(vec(mean(mx_a; dims = 2)), vec(mean(mx_b; dims = 2))).t[]^2
# points: subjects × levels × channels × time points; NaN: subject left out of the point
mx_x = randn(Xoshiro(11), 6, 2, 3, 10)
mx_y = randn(Xoshiro(12), 5, 2, 3, 10)
mx_r = mass_anova_mixed(mx_x, mx_y)
@test size(mx_r.interaction.f) == (3, 10)
@test mx_r.within.f[2, 4] ≈ mass_anova_mixed(mx_x[:, :, 2, 4], mx_y[:, :, 2, 4]).within.f[]
mx_x[1, 2, 2, 4] = NaN
mx_r = mass_anova_mixed(mx_x, mx_y)
@test mx_r.interaction.f[2, 4] ≈
      mass_anova_mixed(mx_x[2:end, :, 2, 4], mx_y[:, :, 2, 4]).interaction.f[]
@test mx_r.interaction.df2[2, 4] == 8 && mx_r.interaction.df2[1, 1] == 9
@test_throws ArgumentError mass_anova_mixed(mx_g1, mx_g2[:, 1:2])
@test_throws ArgumentError mass_anova_mixed(mx_g1[:, 1:1], mx_g2[:, 1:1])
# mass_perm: interaction in channel 2, time points 10:20 (group 1 changes, group 2 not)
mx_x = randn(Xoshiro(13), 10, 2, 3, 30)
mx_y = randn(Xoshiro(14), 9, 2, 3, 30)
mx_x[:, 2, 2, 10:20] .+= 2
mx_c = mass_perm(mx_x, mx_y; test = :anova_mixed, nperm = 300, rng = Xoshiro(1))
# 1 degree of freedom: signed t; level 1 − level 2 smaller in group 1 → negative
@test mx_c.clusters.sign[1] == -1 && mx_c.clusters.p[1] < 0.05
@test all(mx_c.mask[2, 12:18]) && !any(mx_c.mask[[1, 3], :])
@test mx_c.stat .^ 2 ≈ mass_anova_mixed(mx_x, mx_y).interaction.f
@test mx_c.stat ≈ mass_ttest(mx_x[:, 1, :, :] .- mx_x[:, 2, :, :],
    mx_y[:, 1, :, :] .- mx_y[:, 2, :, :]).t
@test mx_c.p ≈ mass_anova_mixed(mx_x, mx_y).interaction.p
@test mass_perm(mx_x, mx_y; test = :anova_mixed, tail = :left, nperm = 100,
    rng = Xoshiro(1)).clusters.sign[1] == -1
# main effects: the within effect is found, the between effect is weaker
mx_w = mass_perm(mx_x, mx_y; test = :anova_mixed, effect = :within, nperm = 300,
    rng = Xoshiro(1))
@test mx_w.clusters.p[1] < 0.05 && mx_w.stat .^ 2 ≈ mass_anova_mixed(mx_x, mx_y).within.f
mx_b = mass_perm(mx_x, mx_y; test = :anova_mixed, effect = :between, nperm = 300,
    rng = Xoshiro(1))
@test mx_b.stat .^ 2 ≈ mass_anova_mixed(mx_x, mx_y).between.f
# 3 groups: F (right-tailed)
mx_z = randn(Xoshiro(15), 8, 2, 3, 30)
mx_c = mass_perm(mx_x, mx_y, mx_z; test = :anova_mixed, nperm = 300, rng = Xoshiro(1))
@test mx_c.stat ≈ mass_anova_mixed(mx_x, mx_y, mx_z).interaction.f
@test mx_c.clusters.p[1] < 0.05 && all(mx_c.mask[2, 12:18])
@test_throws ArgumentError mass_perm(
    mx_x,
    mx_y,
    mx_z;
    test = :anova_mixed,
    tail = :right,
)
@test_throws ArgumentError mass_perm(mx_x, mx_y; test = :anova_mixed, effect = :xyz)
@test_throws ArgumentError mass_perm(mx_x; test = :anova_mixed)
@test_throws ArgumentError mass_perm(mx_x, mx_y[:, 1:1, :, :]; test = :anova_mixed)
# family-wise error rate under the null hypothesis of no interaction (with a main effect
# of the visits)
mx_fp = 0
for s = 1:60
    mx_n1 = randn(Xoshiro(200 + s), 8, 2, 3, 20)
    mx_n2 = randn(Xoshiro(300 + s), 7, 2, 3, 20)
    mx_n1[:, 2, :, :] .+= 1
    mx_n2[:, 2, :, :] .+= 1
    global mx_fp += any(
        mass_perm(mx_n1, mx_n2; test = :anova_mixed, nperm = 100,
            rng = Xoshiro(s)).mask,
    )
end
@test mx_fp / 60 <= 0.12

@info "Test: mass_anova() factorial, mass_perm(; test = :anova_factorial)"
# 2 groups × 2 sexes (4, 3, 5, 4 subjects) × a (2 levels) × b (3 levels); columns: a1b1, a2b1,
# a1b2, ...; reference: R afex::aov_ez(type = 3), correction = "none", "GG" and "HF"
mf_x = [
    -1.21 0.87 -0.87 2.79 5.54 -0.65;
    -0.24 1.54 -1.09 0.15 -0.05 3.03;
    2.18 1.01 2.71 0.82 3.62 4.75;
    -0.25 0.65 -1.77 2.16 3.82 -0.08;
    -0.08 1.8 1.33 -1.78 3.48 2.95;
    -0.61 0.37 -2.84 1 0.91 -0.29;
    0.18 -0.59 -2.14 0.62 1.64 4.14;
    0.15 3.01 1.21 3.45 -0.24 4.62;
    -1 0.67 -2.29 2.23 1.4 3.53;
    1.23 2.06 4.99 3.2 -0.09 4.79;
    1.12 2.05 2.09 1.12 -2.01 1.58;
    0.58 -0.83 -1.7 1.76 -2.8 -5.12;
    -0.49 -0.07 1.03 2.32 -1.77 -1.86;
    -0.58 -1.71 2.69 1.62 4.31 2.6;
    1.35 0.29 1.26 -1.22 -0.12 -0.34;
    0.84 1.12 1 -0.02 0.38 -0.25
]
mf_x = reshape(mf_x, 16, 2, 3)
mf_x0 = mf_x
mf_g = [fill(1, 4); fill(2, 3); fill(3, 5); fill(4, 4)]
mf_b = (group = ["p", "c", "p", "c"][mf_g], sex = ["f", "f", "m", "m"][mf_g])
mf_w = (a = 2, b = 3)
mf_r = mass_anova(mf_x; between = mf_b, within = mf_w, sphericity = :none)
@test collect(keys(mf_r)) == [:group, :sex, :a, :b, :group_x_sex, :group_x_a, :group_x_b,
    :sex_x_a, :sex_x_b, :a_x_b, :group_x_sex_x_a, :group_x_sex_x_b, :group_x_a_x_b,
    :sex_x_a_x_b, :group_x_sex_x_a_x_b]
for (e, d1, d2, f, p) in (
    (:group, 1, 12, 1.1034456303024, 0.314206230274),
    (:sex, 1, 12, 0.0482087341683, 0.829900553887),
    (:group_x_sex, 1, 12, 0.0194922801781, 0.891280264458),
    (:a, 1, 12, 3.3745215650465, 0.091091022718),
    (:group_x_a, 1, 12, 2.8545573407270, 0.116905310395),
    (:sex_x_a, 1, 12, 0.0001156280702, 0.991597176948),
    (:group_x_sex_x_a, 1, 12, 4.9604020111423, 0.045841436859),
    (:b, 2, 24, 2.4352619410965, 0.108912800435),
    (:group_x_b, 2, 24, 0.2247336423205, 0.800390801565),
    (:sex_x_b, 2, 24, 6.3987523836883, 0.005925356129),
    (:group_x_sex_x_b, 2, 24, 0.2007624155046, 0.819466699413),
    (:a_x_b, 2, 24, 0.2855292974577, 0.754133944627),
    (:group_x_a_x_b, 2, 24, 0.0844101473079, 0.919325845520),
    (:sex_x_a_x_b, 2, 24, 1.1532462512165, 0.332490730003),
    (:group_x_sex_x_a_x_b, 2, 24, 0.6245048398017, 0.544004778622),
)
    @test mf_r[e].f[] ≈ f rtol = 1e-8
    @test mf_r[e].p[] ≈ p rtol = 1e-8
    @test (mf_r[e].df1[], mf_r[e].df2[], mf_r[e].eps[]) == (d1, d2, 1)
end
for (sp, e, d1, p) in (
    (:gg, :sex_x_b, 1.503620890, 0.01239091092),
    (:hf, :sex_x_b, 1.671726163, 0.00964093463),
    (:gg, :a_x_b, 1.362977002, 0.67110562936), (:hf, :a_x_b, 1.477734985, 0.68885799006),
)
    local r = mass_anova(mf_x; between = mf_b, within = mf_w, sphericity = sp)[e]
    @test r.df1[] ≈ d1 rtol = 1e-8
    @test r.p[] ≈ p rtol = 1e-8
end
# within-subject factors only
mf_r = mass_anova(mf_x; within = mf_w)
@test mf_r.a_x_b.f[] ≈ 0.2132871679 && mf_r.a_x_b.p[] ≈ 0.72408259060
@test mf_r.b.f[] ≈ 1.3509357225 && mf_r.b.p[] ≈ 0.27242808963
# one factor or one factor of each type: as the other functions, also with missing values
mf_u, mf_v = randn(Xoshiro(1), 9, 3, 4, 10), randn(Xoshiro(2), 7, 3, 4, 10)
mf_u[2, 1, 3, 7] = NaN
mf_v[1, :, 2, :] .= NaN
mf_uv = cat(mf_u, mf_v; dims = 1)
mf_gr = (g = [fill("x", 9); fill("y", 7)],)
for sp in (:gg, :hf, :none), q in (:f, :df1, :df2, :p, :eps)
    local r = mass_anova(mf_uv; between = mf_gr, within = (v = 3,), sphericity = sp)
    local s = mass_anova_mixed(mf_u, mf_v; sphericity = sp)
    @test r.g[q] ≈ s.between[q] && r.v[q] ≈ s.within[q] && r.g_x_v[q] ≈ s.interaction[q]
    @test mass_anova(mf_u; within = (v = 3,), sphericity = sp).v[q] ≈
          mass_anova_rm(mf_u; sphericity = sp)[q]
end
@test mass_anova(mf_uv[:, 1, :, :]; between = mf_gr).g.p ≈
      mass_anova(mf_u[:, 1, :, :], mf_v[:, 1, :, :]).p
@test_throws ArgumentError mass_anova(mf_x)
@test_throws ArgumentError mass_anova(mf_x; within = (a = 3, b = 2))
@test_throws ArgumentError mass_anova(mf_x; within = (a = 1, b = 3))
@test_throws ArgumentError mass_anova(mf_x; between = (g = [1, 2],), within = mf_w)
@test_throws ArgumentError mass_anova(mf_x; between = (a = mf_g,), within = mf_w)
@test_throws ArgumentError mass_anova(mf_x; between = (g = mf_g, h = mf_g), within = mf_w)
# permutation tests: the statistic of all effects, signed t with 1 degree of freedom
mf_x = randn(Xoshiro(3), 16, 2, 3, 3, 20)
mf_x[1, 1, 2, 3, 5] = NaN
mf_r = mass_anova(mf_x; between = mf_b, within = mf_w)
for e in
    ([:group], [:a], [:b], [:group, :sex], [:a, :b], [:group, :a], [:group, :sex, :a, :b])
    local r = mass_perm(mf_x; between = mf_b, within = mf_w, effect = e, nperm = 10)
    local f = mf_r[Symbol(join(e, "_x_"))].f
    @test (:b in e ? r.stat : r.stat .^ 2) ≈ f
end
# the same permutations as the paired t-test and the mixed ANOVA
mf_kw = (; method = :max, nperm = 100)
mf_p = mass_perm(mf_u[:, 1:2, :, :]; within = (v = 2,), rng = Xoshiro(1), mf_kw...)
mf_q =
    mass_perm(mf_u[:, 1, :, :], mf_u[:, 2, :, :]; paired = true, rng = Xoshiro(1), mf_kw...)
@test mf_p.stat ≈ mf_q.stat && mf_p.null ≈ mf_q.null && mf_p.p ≈ mf_q.p
mf_p = mass_perm(mf_uv[:, :, 1, :]; between = mf_gr, within = (v = 3,), rng = Xoshiro(1),
    mf_kw...)
mf_q = mass_perm(mf_u[:, :, 1, :], mf_v[:, :, 1, :]; test = :anova_mixed, rng = Xoshiro(1),
    mf_kw...)
@test mf_p.stat ≈ mf_q.stat && mf_p.null ≈ mf_q.null
# a × b interaction in channel 2, time points 5:12; not the main effect of the group
mf_x = randn(Xoshiro(4), 16, 2, 3, 3, 20)
mf_x[:, 1, 1, 2, 5:12] .+= 4
for me in (:cluster, :max, :tfce)
    local r =
        mass_perm(mf_x; method = me, between = mf_b, within = mf_w, effect = [:a, :b],
            nperm = 200, rng = Xoshiro(1))
    @test all(r.mask[2, 6:11]) && !any(r.mask[[1, 3], :])
    @test !any(
        mass_perm(mf_x; method = me, between = mf_b, within = mf_w, effect = :group,
            nperm = 200, rng = Xoshiro(1)).mask,
    )
end
# family-wise error rate: 3 levels with unequal variances (no sphericity), large other effects
mf_fp = zeros(2)
for s = 1:100
    local x = randn(Xoshiro(400 + s), 16, 2, 3, 5) .* reshape([1, 1, 4], 1, 1, 3, 1)
    x[:, 1, :, :] .+= 2
    x[mf_b.group .== "p", :, :, :] .+= 2
    for (i, e) in enumerate((:b, :sex))
        mf_fp[i] += any(
            mass_perm(x; method = :max, between = mf_b, within = mf_w, effect = e,
                nperm = 99, rng = Xoshiro(s)).mask,
        )
    end
end
@test all(mf_fp ./ 100 .<= 0.12)
@test_throws ArgumentError mass_perm(mf_x; within = mf_w, effect = :xyz)
@test_throws ArgumentError mass_perm(mf_x; within = mf_w, tail = :right)
@test_throws ArgumentError mass_perm(mf_x; within = mf_w, test = :anova_rm)
@test_throws ArgumentError mass_perm(mf_x; within = mf_w, paired = true)
@test_throws ArgumentError mass_perm(mf_x, mf_x; within = mf_w)

@info "Test: mass_anova(), mass_perm(): covariates (regression, ANCOVA)"
# the data of the factorial design above, 2 covariates; reference: R car::Anova(type = 3) (sum
# contrasts, centered covariates), the slopes differing between the groups: group * sex * age + iq
mc_age = [23, 41, 35, 28, 52, 47, 31, 60, 38, 26, 44, 57, 33, 49, 29, 36]
mc_iq = [101, 95, 110, 99, 104, 120, 92, 108, 97, 115, 103, 88, 106, 111, 94, 100]
mc_c = (age = mc_age, iq = mc_iq)
mc_r = mass_anova(mf_x0; between = mf_b, within = mf_w, covariates = mc_c)
@test length(mc_r) == 15 + 2 * 16 &&
      collect(keys(mc_r))[16:20] == [:age, :group_x_age, :sex_x_age, :a_x_age, :b_x_age]
for (e, d1, d2, f, p) in (
    (:group, 1, 10, 2.106609604958133, 0.17730200513215),
    (:group_x_sex, 1, 10, 0.000463084167638, 0.98325467112461),
    (:age, 1, 10, 0.550904248816407, 0.47502111846151),
    (:iq, 1, 10, 5.540096638782392, 0.04038214516654),
    (:a, 1, 10, 2.805248090751519, 0.12489555636212),
    (:a_x_age, 1, 10, 0.022533228467369, 0.88366179682574),
    (:group_x_sex_x_a, 1, 10, 3.460556032247328, 0.09247597976803),
    (:b, 2, 20, 2.204024895472459, 0.15663219753),
    (:sex_x_b, 2, 20, 5.668147358784107, 0.02406026274),
    (:b_x_iq, 2, 20, 1.048450499079462, 0.34970139884),
    (:a_x_b_x_age, 2, 20, 0.028796912373925, 0.92513457995),
    # separate slopes
    (:group_x_age, 1, 7, 0.00220826239889, 0.9638320582544),
    (:group_x_sex_x_age, 1, 7, 0.79562408901876, 0.4020245790004),
    (:group_x_a_x_age, 1, 7, 2.59474957982509, 0.1512536147790),
    (:sex_x_b_x_age, 2, 14, 1.64026848878576, 0.23979907938),
    (:group_x_a_x_b_x_age, 2, 14, 3.32320649506080, 0.10696960812),
)
    @test mc_r[e].f[] ≈ f rtol = 1e-8
    @test mc_r[e].p[] ≈ p rtol = 1e-8
    @test mc_r[e].df2[] ≈ d2 * mc_r[e].eps[] && mc_r[e].df1[] ≈ d1 * mc_r[e].eps[]
end
@test mc_r.b.eps[] ≈ 0.6895287248 rtol = 1e-8
@test mass_anova(mf_x0; between = mf_b, within = mf_w, covariates = mc_c,
    sphericity = :hf).a_x_b.p[] ≈ 0.70304219273 rtol = 1e-8
# regression: R lm(y ~ age + iq), cor.test()
mc_y = mf_x0[:, 1, 1]
mc_r = mass_anova(mc_y; covariates = mc_c)
@test keys(mc_r) == (:age, :iq) && mc_r.age.slope[] ≈ -0.00543251584268 &&
      mc_r.iq.slope[] ≈ 0.00160629944661 && mc_r.age.p[] ≈ 0.819181920958
@test mc_r.age.r[] ≈ -0.2332735044051 / sqrt(0.2332735044051^2 + 13)
mc_r = mass_anova(mc_y; covariates = (age = mc_age,))
@test mc_r.age.r[] ≈ -0.0635885608264 && mc_r.age.p[] ≈ cor_test(mc_age, mc_y).p
# missing values: as without these subjects; interaction with 2 levels: slope of the difference
mc_x = randn(Xoshiro(1), 16, 2, 3, 20)
mc_x[2:3, 1, 2, :] .= NaN
mc_k = [1; 4:16]
mc_r = mass_anova(mc_x; within = (v = 2,), covariates = (age = mc_age,))
mc_s =
    mass_anova(mc_x[mc_k, :, 2:2, :]; within = (v = 2,), covariates = (age = mc_age[mc_k],))
@test all(mc_r[e][q][2:2, :] ≈ mc_s[e][q] for e in keys(mc_s) for q in keys(mc_s[e]))
mc_d = mc_x[mc_k, 1, 2, :] .- mc_x[mc_k, 2, 2, :]
@test mc_r.v_x_age.r[2, :] ≈ vec(cor(mc_age[mc_k], mc_d))
@test mc_r.v_x_age.slope[2, :] ≈ vec(cov(mc_age[mc_k], mc_d)) ./ var(mc_age[mc_k])
# errors: length, missing value, constant, not separable from the groups, names
for c in (
    (age = mc_age[1:3],), (age = [NaN; mc_age[2:end]],), (age = fill(3, 16),),
    (age = mf_b.group .== "p",), (group = mc_age,), (age = mc_age, a2 = 2 .* mc_age),
    (age = string.(mc_age),),
)
    @test_throws ArgumentError mass_anova(mf_x0; between = mf_b, within = mf_w,
        covariates = c)
end
# permutation tests: signed t, all effects
mc_x = randn(Xoshiro(3), 16, 2, 3, 3, 20)
mc_x[1, 1, 2, 3, 5] = NaN
mc_r = mass_anova(mc_x; between = mf_b, within = mf_w, covariates = mc_c)
for e in ([:group], [:a], [:age], [:b, :iq], [:group, :age], [:a, :age], [:sex, :b])
    local r = mass_perm(mc_x; between = mf_b, within = mf_w, covariates = mc_c, effect = e,
        nperm = 10)
    local f = mc_r[Symbol(join(e, "_x_"))]
    @test (:b in e ? r.stat : r.stat .^ 2) ≈ f.f
    haskey(f, :slope) && @test sign.(r.stat) == sign.(f.slope) == sign.(f.r)
end
# without other covariates: permutations of the covariate
mc_x = randn(Xoshiro(5), 16, 3, 20)
mc_p = mass_perm(mc_x; method = :max, covariates = (age = mc_age,), nperm = 20,
    rng = Xoshiro(1))
mc_rg = Xoshiro(1)
@test mc_p.null ≈ map(1:20) do _
    r = cor(mc_age[sortperm(randperm(mc_rg, 16))], reshape(mc_x, 16, :))
    maximum(abs, r .* sqrt.(14 ./ (1 .- r .^ 2)))
end
# an effect of the age in channel 2, time points 5:12; not of the iq
mc_x[:, 2, 5:12] .+= 0.15 .* mc_age
for me in (:cluster, :max, :tfce)
    local kw = (; method = me, covariates = mc_c, nperm = 200)
    local r = mass_perm(mc_x; effect = :age, tail = :right, rng = Xoshiro(1), kw...)
    @test all(r.mask[2, 6:11]) && !any(r.mask[[1, 3], :]) && all(r.stat[2, 6:11] .> 0)
    @test !any(mass_perm(mc_x; effect = :iq, rng = Xoshiro(1), kw...).mask)
end
@test_throws ArgumentError mass_perm(mc_x; covariates = mc_c)
@test_throws ArgumentError mass_perm(mc_x; covariates = mc_c, effect = [:age, :iq])
@test_throws ArgumentError mass_perm(mc_x; covariates = mc_c, effect = :age, test = :ttest)
@test_throws ArgumentError mass_perm(mc_x[1:3, :, :]; effect = :age,
    covariates = (age = mc_age[1:3], iq = mc_iq[1:3]))

@info "Test: effect_size()"
# reference: R effectsize::cohens_d(), hedges_g(), t_to_d(); partial η²: limits of the
# noncentrality parameter of R pf(), converted as in Steiger (2004)
es_x, es_y = mf_x0[:, 1, 1], mf_x0[:, 2, 1]
for (kw, es, lo, hi) in (
    ((; type = :d), -0.523373962494, -1.224565602284, 0.186209194261),
    ((; type = :g), -0.510161061384, -1.193650682237, 0.181508227370),
    ((; type = :d, paired = true), -0.4242117566351, -0.9303810627253, 0.0947776399932),
    ((; type = :g, paired = true), -0.402580175602, -0.882938687460, 0.089944699445),
)
    local e = effect_size(es_x, es_y; kw...)
    @test e.es[] ≈ es rtol = 1e-8
    @test e.lo[] ≈ lo rtol = 1e-6
    @test e.hi[] ≈ hi rtol = 1e-6
    @test e.type === kw.type && e.cl == 0.95
end
es_r = effect_size(es_x; mu = 0.5, type = :d)
@test es_r.es[] ≈ -0.319983938839
@test es_r.lo[] ≈ -0.817932461972 rtol = 1e-6
for (f, a, b, es, lo, hi) in (
    (4.2, 2, 30, 0.21875, 0.00026032411556, 0.415087062556),
    (0.3, 2, 30, 0.0196078431373, 0, 0.14135255236),
    (25, 1, 14, 0.641025641026, 0.243377186863, 0.784711523608),
    (300, 3, 60, 0.9375, 0.90176891589, 0.952066297225),
)
    local e = effect_size((f = fill(f), df1 = fill(a), df2 = fill(b)))
    @test e.type === :eta2 && e.es[] ≈ es
    @test isapprox(e.lo[], lo; rtol = 1e-6) && isapprox(e.hi[], hi; rtol = 1e-6)
end
# arrays, missing values; the interval contains 0 if the test is not significant
es_a, es_b = randn(Xoshiro(1), 12, 3, 40) .+ 0.5, randn(Xoshiro(2), 12, 3, 40)
es_a[2, 1, 4] = NaN
for p in (true, false)
    local e = effect_size(es_a, es_b; paired = p)
    local t = mass_ttest(es_a, es_b; paired = p)
    @test size(e.es) == (3, 40) && all(e.lo .< e.es .< e.hi)
    @test (t.p .< 0.05) == ((e.lo .> 0) .| (e.hi .< 0))
    local ok = p ? [1; 3:12] : 1:12
    @test e.es[1, 4] ≈ effect_size(es_a[[1; 3:12], 1, 4], es_b[ok, 1, 4]; paired = p).es[]
end
# results of the tests: effects of a factorial design, sphericity correction, covariates
es_r = mass_anova(mf_x0; between = mf_b, within = mf_w, covariates = mc_c)
@test effect_size(es_r.sex_x_b).es[] ≈ 5.668147358784107 * 2 / (5.668147358784107 * 2 + 20)
@test effect_size(es_r.sex_x_b) == effect_size(
    mass_anova(mf_x0; between = mf_b, within = mf_w, covariates = mc_c,
        sphericity = :none).sex_x_b,
)
es_e = effect_size(mass_anova(mc_y; covariates = (age = mc_age,)).age)
@test es_e.type === :r && es_e.es[] ≈ cor(mc_age, mc_y)
@test (es_e.lo[], es_e.hi[]) == cir(mc_age, mc_y) ||
      collect((es_e.lo[], es_e.hi[])) ≈ collect(cir(mc_age, mc_y))
@test effect_size(es_r.age; type = :eta2).es[] ≈ es_r.age.r[]^2
# coverage of the 95% confidence intervals: d = 0.8 (12 + 10 observations), η² = 0.2 (3 groups)
es_a, es_b = randn(Xoshiro(3), 12, 4000) .+ 0.8, randn(Xoshiro(4), 10, 4000)
es_e = effect_size(es_a, es_b; type = :d)
@test 0.94 < mean(es_e.lo .<= 0.8 .<= es_e.hi) < 0.96
@test abs(mean(effect_size(es_a, es_b; type = :g).es) - 0.8) < 0.03 <
      mean(es_e.es) - 0.8 + 0.01
es_m = [1, 0, -1] .* sqrt(0.25 * 3 / 2)
es_e = effect_size(mass_anova((randn(Xoshiro(4 + i), 10, 4000) .+ es_m[i] for i = 1:3)...))
@test 0.94 < mean(es_e.lo .<= 0.2 .<= es_e.hi) < 0.96
# extreme values and points without a statistic
es_e = effect_size([1.0 2; 1 2.0001; 1 2]; type = :d)
@test isnan(es_e.es[1]) && isnan(es_e.lo[1]) && es_e.lo[2] < es_e.es[2] < es_e.hi[2]
@test_throws ArgumentError effect_size(es_x, es_y; type = :eta2)
@test_throws ArgumentError effect_size(es_x; paired = true)
@test_throws ArgumentError effect_size(es_x, es_y[1:3]; paired = true)
@test_throws ArgumentError effect_size(es_x, es_y; cl = 1.0)
@test_throws ArgumentError effect_size(es_x, es_y; mu = 1)
@test_throws ArgumentError effect_size(es_r.sex_x_b; type = :g)
@test_throws ArgumentError effect_size(es_r)

@info "Test: mass_perm(; method = :max)"
mp_x = randn(Xoshiro(21), 8, 2, 25)
mp_x[:, 1, 5:9] .+= 1.5
# all 2^8 sign flips
mp_t(d) = vec(mean(d; dims = 1)) ./ (vec(std(d; dims = 1)) ./ sqrt(size(d, 1)))
mp_z = reshape(mp_x, 8, :)
mp_f = [[(k >> i) & 1 == 1 ? -1.0 : 1.0 for i = 0:7] for k = 0:255]
for (tail, f) in ((:both, x -> abs.(x)), (:right, identity), (:left, x -> -x))
    local null = [maximum(f(mp_t(mp_z .* g))) for g in mp_f]
    local p = [mean(null .>= t - 1e-10) for t in f(mp_t(mp_z))]
    local r = mass_perm(mp_x; method = :max, tail, nperm = 20000, rng = Xoshiro(1))
    @test r.stat ≈ mass_ttest(mp_x).t && r.p ≈ mass_ttest(mp_x; tail).p
    @test maximum(abs, vec(r.p_adj) .- p) < 0.02
    # critical value
    @test r.mask == (r.p_adj .< 0.05) == (reshape(f(vec(r.stat)), 2, 25) .> r.threshold)
    @test length(r.null) == 20000 && r.threshold in r.null
    @test DataFrames.nrow(r.clusters) == 0 && all(iszero, r.cluster_id)
    @test all(r.p_adj .>= r.p .- 0.02)
end
# Fmax: all 6^4 permutations of 3 conditions in 4 subjects
mp_q = randn(Xoshiro(22), 4, 3, 12)
mp_q[:, 1, 3:4] .+= 2
mp_p = [[1, 2, 3], [1, 3, 2], [2, 1, 3], [2, 3, 1], [3, 1, 2], [3, 2, 1]]
mp_F(x) = mass_anova_rm(x; sphericity = :none).f
mp_n = map(Iterators.product(mp_p, mp_p, mp_p, mp_p)) do ps
    return maximum(mp_F(cat([mp_q[s:s, ps[s], :] for s = 1:4]...; dims = 1)))
end
r = mass_perm(mp_q; method = :max, test = :anova_rm, nperm = 20000, rng = Xoshiro(1))
@test r.p_adj ≈ [mean(mp_n .>= f - 1e-10) for f in mp_F(mp_q)] atol = 0.02
# the other tests: an effect in channel 2, time points 10:15
mp_g(s, n, d...) = randn(Xoshiro(s), n, d..., 3, 30)
mp_a, mp_b, mp_c = mp_g(23, 14), mp_g(24, 12), mp_g(25, 13)
mp_a[:, 2, 10:15] .+= 3
for (args, kw) in (
    ((mp_a, mp_b), (;)), ((mp_a[1:12, :, :], mp_b), (; paired = true)),
    ((mp_a, mp_b, mp_c), (;)),
    ((mp_a, mp_b), (; tail = :right)),
)
    local r = mass_perm(args...; method = :max, rng = Xoshiro(1), kw...)
    @test all(r.mask[2, 10:15]) && count(r.mask) <= 7
end
mp_m = mp_g(26, 12, 2)
mp_m[:, 1, 2, 10:15] .+= 4
r = mass_perm(mp_m, mp_g(27, 12, 2); method = :max, test = :anova_mixed, rng = Xoshiro(1))
@test all(r.mask[2, 10:15]) && all(>(0), r.stat[r.mask]) && count(r.mask) <= 7
# the opposite tail, reproducible results
@test !any(mass_perm(mp_a, mp_b; method = :max, tail = :left, rng = Xoshiro(1)).mask)
@test mass_perm(mp_a, mp_b; method = :max, nperm = 50, rng = Xoshiro(1)).null ==
      mass_perm(mp_a, mp_b; method = :max, nperm = 50, rng = Xoshiro(1)).null
# missing values: a channel without data, a point without one observation
mp_d = copy(mp_a)
mp_d[:, 3, :] .= NaN
mp_d[1, 1, 1] = NaN
r = mass_perm(mp_d, mp_b; method = :max, nperm = 200, rng = Xoshiro(1))
@test all(isnan, r.p_adj[3, :]) && !any(r.mask[3, :]) && !isnan(r.p_adj[1, 1])
@test all(r.mask[2, 10:15]) && all(isfinite, r.null)
# too few permutations for alpha
r = mass_perm(mp_a, mp_b; method = :max, nperm = 10, rng = Xoshiro(1))
@test r.threshold == Inf && !any(r.mask)
# family-wise error rate under the null hypothesis (nominal 0.05)
fp = count(1:200) do s
    d = randn(Xoshiro(300 + s), 12, 3, 40)
    return any(mass_perm(d; method = :max, nperm = 200, rng = Xoshiro(s)).mask)
end
@test 0.01 <= fp / 200 <= 0.1
@test_throws ArgumentError mass_perm(mp_a; method = :xyz)
@test_throws ArgumentError mass_perm(mp_a; method = :max, ch_adj = trues(3, 3))
@test_throws ArgumentError mass_perm(mp_a, mp_b, mp_c; method = :max, tail = :left)

@info "Test: mass_perm(; method = :tfce)"
# scores of small examples: integral of √(extent) · h² between the heights of the points
function tf_s(st, sz; nbr = nothing, ftest = false, tail = :both, E = 0.5, H = 2)
    e = zeros(length(st))
    NA._tfce!(e, st, sz, ftest, tail, nbr, E, H, NA._tfce_buffers(length(st)))
    return e
end
tf_i(a, b, n) = sqrt(n) * (b^3 - a^3) / 3
@test tf_s([1.0, 2, 1], (3,)) ≈
      [tf_i(0, 1, 3), tf_i(0, 1, 3) + tf_i(1, 2, 1), tf_i(0, 1, 3)]
# two peaks joined below 1, positive and negative values, missing value
tf_x = [3.0, 1, 2, 0, -1, -2, NaN, -1]
tf_y = [
    tf_i(0, 1, 3) + tf_i(1, 3, 1), tf_i(0, 1, 3), tf_i(0, 1, 3) + tf_i(1, 2, 1), 0,
    -tf_i(0, 1, 2), -tf_i(0, 1, 2) - tf_i(1, 2, 1), NaN, -tf_i(0, 1, 1),
]
@test isapprox(tf_s(tf_x, (8,)), tf_y; nans = true)
@test isapprox(tf_s(-tf_x, (8,)), -tf_y; nans = true)
@test isapprox(tf_s(tf_x, (8,); tail = :right), max.(tf_y, 0); nans = true)
@test isapprox(tf_s(tf_x, (8,); tail = :left), min.(tf_y, 0); nans = true)
# exponents; F: square root
@test tf_s([1.0, 2], (2,); E = 1, H = 1) ≈ [2 * 1 / 2, 2 * 1 / 2 + (4 - 1) / 2]
@test tf_s([1.0, 4, 1], (3,); ftest = true) ≈ tf_s([1.0, 2, 1], (3,))
# channels × time points: connected only by the channel adjacency
tf_z = [1.0 0 0; 2 0 1]
@test tf_s(vec(tf_z), (2, 3)) ≈ [tf_i(0, 1, 1), tf_i(0, 2, 1), 0, 0, 0, tf_i(0, 1, 1)]
@test tf_s(vec(tf_z), (2, 3); nbr = [[2], [1]]) ≈
      [tf_i(0, 1, 2), tf_i(0, 1, 2) + tf_i(1, 2, 1), 0, 0, 0, tf_i(0, 1, 1)]
# random data (3 dimensions) and the sum over many thresholds
tf_r = randn(Xoshiro(1), 4 * 6 * 7)
tf_n = [[2], [1, 3], [2], Int64[]]
tf_b = zeros(length(tf_r))
for h = 0.0025:0.005:maximum(abs, tf_r)
    local c = NA._cp_clusters(tf_r, (4, 6, 7), h, false, :both, tf_n)
    local n = NA._cp_sizes(c.id, length(c.sign))
    for i in eachindex(tf_r)
        c.id[i] > 0 && (tf_b[i] += c.sign[c.id[i]] * sqrt(n[c.id[i]]) * h^2 * 0.005)
    end
end
@test tf_s(tf_r, (4, 6, 7); nbr = tf_n) ≈ tf_b rtol = 0.01
# permutation test
tf_c = randn(Xoshiro(32), 12, 4, 40)
tf_a = randn(Xoshiro(31), 14, 4, 40)
tf_a[:, 2:3, 15:25] .+= 1.2
tf_adj = [abs(i - j) == 1 for i = 1:4, j = 1:4]
r = mass_perm(tf_a; method = :tfce, ch_adj = tf_adj, rng = Xoshiro(1))
@test r.tfce ≈ reshape(
    tf_s(vec(r.stat), (4, 40); nbr = [[2], [1, 3], [2, 4], [3]]), 4, 40)
@test r.p_adj ≈ [(1 + count(>=(abs(e) - 1e-9), r.null)) / 1001 for e in r.tfce]
@test r.mask == (r.p_adj .< 0.05) == (abs.(r.tfce) .> r.threshold)
@test count(r.mask[2:3, 15:25]) >= 18 && count(r.mask) <= 28
@test DataFrames.nrow(r.clusters) == 0 && all(iszero, r.cluster_id)
@test size(mass_perm(tf_a; nperm = 5).tfce) == (0, 0)
@test mass_perm(tf_a; method = :tfce, nperm = 50, rng = Xoshiro(3)).null ==
      mass_perm(tf_a; method = :tfce, nperm = 50, rng = Xoshiro(3)).null
@test !any(mass_perm(tf_a; method = :tfce, tail = :left, rng = Xoshiro(1)).mask[2:3, 15:25])
# F: scores of the square roots, not negative
r = mass_perm(tf_a, tf_c, 2 .* tf_c; method = :tfce, nperm = 20)
@test r.tfce ≈ reshape(tf_s(sqrt.(vec(r.stat)), (4, 40)), 4, 40)
# missing channel
tf_d = copy(tf_a)
tf_d[:, 1, :] .= NaN
r = mass_perm(tf_d; method = :tfce, ch_adj = tf_adj, nperm = 100, rng = Xoshiro(1))
@test all(isnan, r.p_adj[1, :]) && all(isfinite, r.null) && any(r.mask[2, :])
# family-wise error rate under the null hypothesis (nominal 0.05)
fp = count(1:200) do s
    d = randn(Xoshiro(500 + s), 12, 3, 40)
    return any(mass_perm(d; method = :tfce, nperm = 200, rng = Xoshiro(s)).mask)
end
@test 0.01 <= fp / 200 <= 0.1
@test_throws ArgumentError mass_perm(tf_a; method = :tfce, tfce_e = 0)
@test_throws ArgumentError mass_perm(tf_a; method = :tfce, tfce_h = -1)
@test_throws ArgumentError mass_perm(tf_a; method = :tfce, ch_adj = trues(3, 3))

@info "Test: channel_adjacency()"
eeg = import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
load_locs!(eeg;
    file_name = joinpath(testfiles_path, "locs", "standard-10-20-cap19-elmiko.ced"))
adj = channel_adjacency(eeg; ch = ["Fp1", "Fp2", "F3", "O1", "O2"])
@test size(adj) == (5, 5) && adj == adj' && all(adj[i, i] for i = 1:5)
@test adj[1, 2] && adj[4, 5] && !adj[1, 4] && !adj[2, 5]
@test channel_adjacency(eeg; ch = ["Fp1", "O1"], dist = 10) == trues(2, 2)
@test_throws ArgumentError channel_adjacency(eeg; ch = ["Fp1", "xyz"])

@info "Test: mass and cluster statistics with missing values"
let rng = Xoshiro(1), a = randn(rng, 9, 6), b = randn(rng, 11, 6) .+ 0.3,
    c3 = randn(rng, 8, 6)
    # points without missing values: the same with and without them elsewhere
    an, bn = copy(a), copy(b)
    an[2, 3] = bn[5, 3] = NaN
    ok = [1, 2, 4, 5, 6]
    for (f, g) in (
        (() -> mass_ttest(a), () -> mass_ttest(an)),
        (() -> mass_ttest(a, b), () -> mass_ttest(an, bn)),
        (
            () -> mass_ttest(a, b; equal_var = false),
            () -> mass_ttest(an, bn; equal_var = false),
        ),
        (() -> mass_anova(a, b, c3), () -> mass_anova(an, bn, c3)),
    )
        x, y = f(), g()
        @test first(x)[ok] ≈ first(y)[ok] && x.p[ok] ≈ y.p[ok]
        @test isfinite(first(y)[3]) && !(first(y)[3] ≈ first(x)[3])
    end
    # the point with missing values: the remaining observations
    @test mass_ttest(an).t[3] ≈ mass_ttest(a[[1; 3:9], :]).t[3]
    @test mass_ttest(an, bn).t[3] ≈ mass_ttest(a[[1; 3:9], :], b[[1:4; 6:11], :]).t[3]
    @test mass_anova(an, bn, c3).f[3] ≈
          mass_anova(a[[1; 3:9], :], b[[1:4; 6:11], :], c3).f[3]
end
# statistics of the permutations: a permutation equal to the data gives the statistics of the data
let rng = Xoshiro(2), D = randn(rng, 10, 7), s = zeros(7)
    NA._cp_perm_sign(D)(s, ones(10))
    @test s ≈ mass_ttest(D).t
    NA._cp_perm_sign(D)(s, -ones(10))
    @test s ≈ -mass_ttest(D).t
end
# the largest cluster of permutations: fast statistics (no missing values) vs the general ones
let rng = Xoshiro(3), x = randn(rng, 8, 1, 30), y = randn(rng, 9, 1, 30),
    z = randn(rng, 8, 1, 30)
    # a channel with missing values is not joined with the first one
    nan_ch(q) = (
        w = fill(0.0, size(q, 1), 1, 30);
        w[1:2, 1, :] .= NaN;
        w .+= 1e-9 .* (1:size(q, 1));
        cat(q, w; dims = 2)
    )
    for g in ((x,), (x, y), (x, y, z))
        c1 = mass_perm(g...; nperm = 100, rng = Xoshiro(5))
        c2 = mass_perm(nan_ch.(g)...; nperm = 100, rng = Xoshiro(5))
        @test vec(c1.mask) == vec(c2.mask[1, :])
    end
end

@test nrow(summary_stats(m1, m2; g = ["a", "b"])) == 2

true
