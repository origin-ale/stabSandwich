# Kicked Ising, exact dense reference script: dense_kim.jl against test/CONVENTIONS.md §2
# "`dense_kim.jl`" (hard-cap plan, step 5d; spec of 2026-12-07). The script runs in child
# processes on the root environment, as in TestKimScript.jl, and its output files are checked
# against §1's dense reference applied gate by gate to the spec circuit (`kim_spec_circuit`,
# `kim_dense_terms`), against Dynamics_kim.jl (`methods=pp`, exact regime) for the draws, the
# file format and N = 18, and against the §2 consequences. Only the values are claimed (§2
# "Method"), so the fast Walsh–Hadamard transform, the norm and the phase vectors are checked
# only through them.
#
# Script runs (slow tier):
#   1. Values vs the dense reference, `:uniform`, t_max = 2N (the claim's limit), pairs
#      (ε_Y, ε_Z) = (0.2, 0.3), (0, 0.3), (0.3, 0), (0, 0), (−0.25, 0.1), atol 1e-10 (§2):
#      N = 1 (no bond; Y1 and the parity sum, the latter with obs_paulis=I and the default
#      obs_sites [1, 1], neither validated under :parities), N = 2 (one bond, no wrap; X2 Z1
#      and parities), N = 5 (odd: wrap bond not antiparallel; X4 Y1 Z2 X5 and parities),
#      N = 6 (the default Z1 Z4 under observable=string, and parities). Also checked: the
#      file layout (headers, labels, rows 0 … t_max, profile = mean and NaN std. err. of one
#      sample), the parameter line, the t = 0 values of §2 (Néel signs, 0 with X/Y,
#      (−1)^⌊N/2⌋). The N = 2 parity sum is −1 at every layer (premise): that run checks the
#      t = 0 value and the layout only.
#   2. `:random`, samples = 2, pairs (0.3, 0.2), (0.1, 0.2) (same ε_Z): N = 7, rng_seed = 7,
#      X2 Y7 X5, t_max = 14; N = 10, the default rng_seed, parities, t_max = 20. Values vs the
#      dense reference with ε_Z,j = ε_Z·u_j, ε_Y,j = ε_Y·v_j from §2's w (premises: v = u,
#      u ↔ v, the other sample's draw and the default seed all change the values); eps_kim.txt
#      rows = the spec draw; std. err. a number. At N = 7, Dynamics_kim.jl with the same
#      draw parameters (methods=pp, t_max = 1): its eps_kim.txt equals this script's below the
#      parameter line (§2: "the same per-qubit deviations as Dynamics_kim.jl's sample i").
#   3. Layout = Dynamics_kim.jl's: N = 4, `:uniform` one sample and `:random` two samples
#      (pairs (0.3, 0.2), (0, 0)), each against Dynamics_kim.jl `methods=pp` (pp_thl = 1e-14,
#      budgets that can't bind) with the same arguments: every line of evs_kim_dense_exact.txt
#      and _full.txt except the parameter line is the line of Dynamics_kim.jl's
#      evs_kim_pp_<tag>.txt and _full.txt, with the data fields after the first replaced by a
#      placeholder (so the layer column, the number of fields, separators, blank lines,
#      comment lines are compared; values are compared within 1e-10). eps_kim.txt identical
#      below the parameter line.
#   4. N = 18 (beyond the dense reference's comfort):
#      - the Clifford point (0, 0), t_max = 36: parities and Z1 Z2 = Dynamics_kim.jl
#        `methods=pp` (exact there: one string, or three), values in {−1, 0, 1}. Weak: at
#        this point both are nearly constant (parities −1; Z1 Z2 −1 then 0);
#      - non-Clifford, Y1, pairs (0.2, 0.3), (−0.25, 0.1), t_max = 4: = Dynamics_kim.jl
#        `methods=pp` at pp_thl = 1e-14 (≤ 5490 strings, exact to rounding), atol 1e-10;
#      - translation by two (§2, uniform deviations, even N): ⟨Z1⟩ = ⟨Z3⟩ at every layer
#        (1e-10), with negatives ⟨Z1⟩ ≠ ⟨Z2⟩ and ⟨Z1⟩ not constant. A missing wrap bond
#        breaks this (qubit 1 is at an open end, qubit 3 is not).
#   5. Defaults: a run with no arguments writes only output/Dynamics_kim_dense_parities, and
#      its parameter line has the values of Dynamics_kim.jl's defaults for N, t_max, εYs,
#      εZs, observable, obs_sites, obs_paulis, eps_mode, samples and rng_seed (read from a
#      Dynamics_kim.jl run with no arguments but cheap PP settings; compared as parsed values,
#      since the spelling is not fixed); the first, middle and last pair's values = the dense
#      reference at every layer (N = 16, beyond the claim's N ≤ 12; atol 1e-10 kept, since
#      the error is rounding only). `observable=string` with no outdir writes only
#      output/Dynamics_kim_dense, headers `P = Z1 Z3` (default obs_sites at N = 4).
#   6. Parallel runs: N = 8, `:random`, samples = 3, three pairs, at -t 1 and -t 3: every
#      output file byte-identical.
#   7. Refusals before any output (nonzero exit, stderr names the parameter, outdir absent):
#      Dynamics_kim.jl's refusals that apply here (eps_mode, samples, pairs, observable, the
#      :string obs_sites / obs_paulis cases, t_max), and N < 1.
#
# Mutants the values runs catch (premises, fast tier; each by at least one run): every Y
# kick's sign flipped (S and S† swapped), every Z kick's sign flipped, every ZZ sign flipped,
# the wrap bond left out, the Y kicks before the Z kicks, the Y kicks first in the layer,
# X kicks instead of Y kicks, ε_Y ↔ ε_Z, the initial state or the observable mirrored
# (qubit 1 taken as the most significant bit), the per-qubit deviations reversed. Symmetries
# hide some of them for some observables, so the cases were chosen for the union: Z^⊗N maps
# the flipped Y signs to the circuit (visible only for an odd number of X and Y in O),
# complex conjugation maps the flipped Z signs (visible only for an odd number of Y), and the
# ZZ signs flipped on every bond of a periodic chain (N ≥ 3) is the circuit up to a phase
# (caught at N = 2 only). A missing 1/2^N normalisation of the transforms scales every
# value: not a premise.
#
# Not checked (the spec leaves them open): whether other files are written (only the three
# named ones are checked), the progress lines, the spelling of list values in the parameter
# line. Not covered: the transform and the phase vectors apart from the values; memory and
# speed at the target N (≈ 24; verification step).
#
# Output layouts the spec leaves open, as assumed here (as in TestKimScript.jl): full files
# as save_full_samples writes them (`# sample <r>` per run, `# run <r>` accepted, then
# `layer value` rows); eps_kim.txt rows at full precision; scalar parameters written as the
# parameter line writes them (Int plain, Symbol without ':').
#
# Tiers: premises and the self-checks of the helpers run in the fast tier; the script runs
# only in the slow tier (gated on dense_kim.jl existing in step 5d; the gate was removed at
# switch-on, 2026-12-07).
#   STABSANDWICH_SLOW=1 julia --project=. -t 2 test/TestDenseKimScript.jl   (or test/runtests.jl)
#
# STABSANDWICH_SCRIPT_DIR (default: the repository root) points the runs at another copy of
# the scripts, and STABSANDWICH_DENSE_GROUPS (e.g. "1,4") runs only the script groups with
# those numbers; both are for scratch mutant runs, not used by the suite.

using Test
using Random: MersenneTwister
using Statistics: mean, std, quantile

const ROOT = dirname(@__DIR__)
const SCRIPT_DIR = get(ENV, "STABSANDWICH_SCRIPT_DIR", ROOT)
const SCRIPT = "dense_kim.jl"
const KIM_SCRIPT = "Dynamics_kim.jl"
const SLOW = get(ENV, "STABSANDWICH_SLOW", "") != ""

isdefined(@__MODULE__, :DenseReference) ||
  include(joinpath(ROOT, "CampsPP", "test", "DisentangleCAMPS", "DenseReference.jl"))
const DR = DenseReference
include(joinpath(ROOT, "CampsPP", "test", "KimSpec.jl"))
include(joinpath(@__DIR__, "KimScriptHelpers.jl"))

const ONLY_GROUPS = split(get(ENV, "STABSANDWICH_DENSE_GROUPS", ""), ',', keepempty = false)

"A group of script runs, skipped when STABSANDWICH_DENSE_GROUPS doesn't name its number."
function script_group(f, name)
  isempty(ONLY_GROUPS) || match(r"^\d+", name).match in ONLY_GROUPS || return
  @testset "$name" begin
    f()
  end
end

const PROFILE, FULL = "evs_kim_dense_exact.txt", "evs_kim_dense_exact_full.txt"

# -- Cases ----------------------------------------------------------------------------------

const PAIRS_U = [(0.2, 0.3), (0.0, 0.3), (0.3, 0.0), (0.0, 0.0), (-0.25, 0.1)]   # (ε_Y, ε_Z)
const RANDOM_PAIRS = [(0.3, 0.2), (0.1, 0.2)]                                   # same ε_Z
pair_args(ps) = ["εYs=$(join(first.(ps), ','))", "εZs=$(join(last.(ps), ','))"]

"""
A run's observable: `obs` (:string or :parities), and for :string the Paulis and sites
(`nothing` = the defaults [:Z, :Z], [1, N ÷ 2 + 1], not passed). `extra` = further arguments.
"""
obscase(N, obs; paulis = nothing, sites = nothing, extra = String[]) = (; N, obs, paulis, sites, extra)

"The observable's script arguments, IXYZ terms, header label `<obs>` and ⟨·⟩ symbol."
function obs_of(c)
  c.obs == :parities && return (["observable=parities"; c.extra], parity_terms(c.N), PARITY_HDR, "⟨O⟩")
  ps = something(c.paulis, [:Z, :Z])
  ss = something(c.sites, [1, c.N ÷ 2 + 1])
  args = ["observable=string"]
  c.paulis === nothing || push!(args, "obs_paulis=$(join(ps, ','))")
  c.sites === nothing || push!(args, "obs_sites=$(join(ss, ','))")
  return ([args; c.extra], string_terms(c.N, ps, ss), "P = $(spec_label(ps, ss))", "⟨P⟩")
end

const VALUE_CASES = [
  obscase(1, :string; paulis = [:Y], sites = [1]),
  obscase(1, :parities; extra = ["obs_paulis=I"]),     # neither used nor validated (§2)
  obscase(2, :string; paulis = [:X, :Z], sites = [2, 1]),
  obscase(2, :parities),
  obscase(5, :string; paulis = [:X, :Y, :Z, :X], sites = [4, 1, 2, 5]),
  obscase(5, :parities),
  obscase(6, :string),                                  # default obs_sites, obs_paulis: Z1 Z4
  obscase(6, :parities)]
const R7 = (c = obscase(7, :string; paulis = [:X, :Y, :X], sites = [2, 7, 5]), seed = 7, samples = 2)
const R10 = (c = obscase(10, :parities), seed = 100, samples = 2)       # default rng_seed

"§2 `:random` w of sample i at pair (εY, εZ), with the seed `seed`."
draw(i, p, N, seed) = spec_w(i, p..., N; rng_seed = seed)

"Per-qubit deviations (ε_Z,j, ε_Y,j) of sample i at pair p: uniform, or from the draw."
function devs(mode, i, p, N; seed = 100)
  mode == :uniform && return (fill(Float64(p[2]), N), fill(Float64(p[1]), N))
  w = draw(i, p, N, seed)
  return (p[2] .* w[1:N], p[1] .* w[N+1:2N])
end

"§2 t = 0 value: Néel signs for a Z-only string, 0 with an X or Y, (−1)^⌊N/2⌋ for the parities."
function t0_value(c)
  c.obs == :parities && return (-1.0)^(c.N ÷ 2)
  ps = something(c.paulis, [:Z, :Z])
  ss = something(c.sites, [1, c.N ÷ 2 + 1])
  ps = length(ps) == 1 ? fill(only(ps), length(ss)) : ps
  any(!=(:Z), ps) && return 0.0
  return prod(isodd(s) ? 1.0 : -1.0 for s in ss)
end

# -- Mutant references (premises) -------------------------------------------------------------

"""
One layer of a deliberately wrong circuit, as (IXYZ string, phase) pairs: signs of the Y, Z
and ZZ phases (`ysign`, `zsign`, `zzsign`), the wrap bond (`wrap`), the kick Pauli (`ykick`)
and the order (`:ZZ_Z_Y` = the spec's, `:ZZ_Y_Z`, `:Y_ZZ_Z`). With the defaults it is the
spec layer.
"""
function mutant_layer(εZv, εYv, N; wrap = true, ysign = 1, zsign = 1, zzsign = 1, ykick = 'Y', order = :ZZ_Z_Y)
  zz = [(kim_pstring(N, 'Z', b), zzsign * -π/4) for b in kim_spec_bonds(N; wrap)]
  zk = [(kim_pstring(N, 'Z', (j,)), zsign * -(π/2 + εZv[j]) / 2) for j in 1:N]
  yk = [(kim_pstring(N, ykick, (j,)), ysign * -(π/2 + εYv[j]) / 2) for j in 1:N]
  return order == :ZZ_Z_Y ? [zz; zk; yk] : order == :ZZ_Y_Z ? [zz; yk; zk] : [yk; zz; zk]
end

"Dense values at layers 0 … t of the mutant layer, from the basis state `ones` (default Néel)."
function mutant_values(εZv, εYv, t, N, terms; ones = kim_neel(N), kw...)
  layer = mutant_layer(εZv, εYv, N; kw...)
  ψ = DR.basis_state(N, ones)
  val() = sum(DR.expect(ψ, P) for P in terms)
  out = [val()]
  for _ in 1:t
    foreach(((P, ϕ),) -> DR.rotate!(ψ, P, ϕ), layer)
    push!(out, val())
  end
  return out
end

const MUTANTS = ["Y signs (S ↔ S†)" => (; ysign = -1), "Z signs" => (; zsign = -1),
                 "ZZ signs" => (; zzsign = -1), "no wrap bond" => (; wrap = false),
                 "Y kicks before Z kicks" => (; order = :ZZ_Y_Z), "Y kicks first" => (; order = :Y_ZZ_Z),
                 "X kicks instead of Y" => (; ykick = 'X')]

"""
For one run (deviations of every (sample, pair)), the largest |reference − mutant| per mutant
name over its samples and pairs, and the largest change of the reference from its t = 0 value.
"""
function mutant_gaps(c, t, pairs; mode = :uniform, samples = 1, seed = 100)
  N = c.N
  _, terms, _, _ = obs_of(c)
  gaps = Dict{String, Float64}()
  moves = 0.0
  bump(k, v) = (gaps[k] = max(get(gaps, k, 0.0), v))
  for i in 1:samples, p in pairs
    εZv, εYv = devs(mode, i, p, N; seed)
    ref = kim_dense_terms(εZv, εYv, t, N, terms)
    moves = max(moves, maximum(abs, ref .- ref[1]))
    for (name, kw) in MUTANTS
      bump(name, maxabsdiff(ref, mutant_values(εZv, εYv, t, N, terms; kw...)))
    end
    bump("ε_Y ↔ ε_Z", maxabsdiff(ref, kim_dense_terms(εYv, εZv, t, N, terms)))
    bump("initial state mirrored", maxabsdiff(ref, mutant_values(εZv, εYv, t, N, terms;
                                                                 ones = [N + 1 - j for j in kim_neel(N)])))
    bump("observable mirrored", maxabsdiff(ref, kim_dense_terms(εZv, εYv, t, N, reverse.(terms))))
    bump("deviations reversed", maxabsdiff(ref, kim_dense_terms(reverse(εZv), reverse(εYv), t, N, terms)))
  end
  return gaps, moves
end

# -- Checks ---------------------------------------------------------------------------------

"Data rows of a file, with every field after the first replaced by `v` (separators kept)."
shape(l) = startswith(l, '#') || isempty(strip(l)) ? l : replace(l, r"(?<=\s)\S+" => "v")

"Every line of `path` but the first (the parameter line), data fields after the first as `v`."
skeleton(path) = isfile(path) ? shape.(readlines(path)[2:end]) : nothing

"""
Checks on the output directory of a dense_kim.jl run: the files, headers (`obs_hdr`, `ev`),
labels in pair order, every sample's run recorded at layers 0 … tmax with the values
`want(i, pair)` (atol), the profile = mean and std. err. of the full file (NaN with one
sample), eps_kim.txt only under :random, and the parameter line (no `outdir=`, the `tokens`).
"""
function check_dense(dir; pairs, samples, obs_hdr, ev, want, tmax, random, tokens = String[], atol = 1e-10)
  r = Dict{String, Bool}()
  keys_ = pairkey.(pairs)
  prof, full = joinpath(dir, PROFILE), joinpath(dir, FULL)
  r["files $PROFILE and $FULL"] = isfile(prof) && isfile(full)
  r[random ? "eps_kim.txt written (:random)" : "no eps_kim.txt (:uniform)"] =
    isfile(joinpath(dir, "eps_kim.txt")) == random
  r["full-file header"] = has_header(full, "[layer, $ev ($obs_hdr); one block per run (# sample r), one set per pair]")
  r["profile header"] = has_header(prof,
    "[layer, mean $ev, std. err., over the runs that recorded the layer, $obs_hdr; one block per pair]")
  labels = [l for f in (prof, full) if isfile(f) for l in label_lines(f)]
  r["every label is # ε_Y = <ε_Y>, ε_Z = <ε_Z>"] = !isempty(labels) &&
    all(occursin(r"^# ε_Y = \S+?, ε_Z = \S+?$", l) for l in labels)
  fr = full_runs(full)
  ok = fr !== nothing && [b[1] for b in fr] == keys_ && all(length(b[2]) == samples for b in fr)
  r["full file: one block per pair in pair order, one run per sample"] = ok
  if ok
    r["full file: every run recorded at layers 0 … t_max"] =
      all(layers == 0:tmax for (_, rs) in fr for (_, layers, _) in rs)
    errs = [maxabsdiff(vals, want(i, p)) for ((_, rs), p) in zip(fr, pairs) for (i, _, vals) in rs]
    r["values = reference (atol $atol)"] = maximum(errs) <= atol
    r["values = reference (atol $atol)"] || println("  max |value − reference| = ", maximum(errs))
    pb = block_rows(prof)
    r["profile: one block per pair, rows l mean err, l = 0 … t_max, statistics of the full file"] =
      [b[1] for b in pb] == keys_ && all(begin
        length(rows) == tmax + 1 && all(begin
            xs = [vals[l + 1] for (_, _, vals) in rs]
            row = rows[l + 1]
            length(row) == 3 && row[1] == l &&
              same(row[2:3], [mean(xs), length(xs) < 2 ? NaN : std(xs) / sqrt(length(xs))])
          end for l in 0:tmax)
      end for ((_, rows), (_, rs)) in zip(pb, fr))
    r[samples == 1 ? "std. err. NaN with one sample" : "std. err. a number with $samples samples"] =
      all(isnan(row[3]) == (samples == 1) for (_, rows) in pb for row in rows if length(row) == 3)
  end
  files = isdir(dir) ? filter(f -> endswith(f, ".txt"), readdir(dir)) : String[]
  r["parameter line: first line `# …`, no outdir= token"] = !isempty(files) && all(begin
      ts = split(first(eachline(joinpath(dir, f))))
      !isempty(ts) && first(ts) == "#" && !any(startswith("outdir="), ts)
    end for f in files)
  isempty(tokens) || merge!(r, check_param_tokens(dir, tokens))
  return r
end

"The parameter-line value of key `k` in `path`, parsed: a vector of Float64 or strings (`nothing` if absent or repeated)."
function param_value(path, k)
  ts = filter(startswith("$k="), split(first(eachline(path))))
  length(ts) == 1 || return nothing
  return [something(tryparse(Float64, x), String(x)) for x in split(split(only(ts), '='; limit = 2)[2], ',')]
end

"""
Run dense_kim.jl with `args`, expecting a refusal before any output: a nonzero exit, stderr
matching `pattern` (it names the offending parameter), and `outdir` not created.
"""
function test_refused(outdir, pattern, args...)
  code, out, err = run_script(SCRIPT, args..., "outdir=$outdir")
  ok = code != 0 && occursin(pattern, err) && !ispath(outdir)
  ok || @info "expected a refusal before any output" args code ispath(outdir) err
  @test ok
end

# -- Fast tier: helpers and premises ---------------------------------------------------------

"Write a dense_kim.jl-shaped output (spec layout) of `vals[(i, pair)]` into `dir`."
function write_fake(dir; pairs, samples, vals, obs_hdr, ev, params = "# N=4 t_max=2 ")
  mkpath(dir)
  open(joinpath(dir, FULL), "w") do io
    println(io, params, "\n# Cycle [layer, $ev ($obs_hdr); one block per run (# sample r), one set per pair]\n")
    for p in pairs
      println(io, "\n# ε_Y = $(Float64(p[1])), ε_Z = $(Float64(p[2]))")
      for i in 1:samples
        println(io, "# sample $i")
        foreach(((l, v),) -> println(io, l - 1, '\t', v), enumerate(vals[(i, p)]))
        println(io)
      end
    end
  end
  open(joinpath(dir, PROFILE), "w") do io
    println(io, params, "\n# Cycle [layer, mean $ev, std. err., over the runs that recorded the layer, $obs_hdr; one block per pair]\n")
    for p in pairs
      println(io, "\n# ε_Y = $(Float64(p[1])), ε_Z = $(Float64(p[2]))")
      for l in eachindex(vals[(1, p)])
        xs = [vals[(i, p)][l] for i in 1:samples]
        println(io, l - 1, '\t', mean(xs), '\t', samples < 2 ? NaN : std(xs) / sqrt(samples))
      end
    end
  end
end

@testset "TestDenseKimScript helpers" begin
  @test shape("3\t0.25\tNaN") == "3\tv\tv" && shape("# ε_Y = 0.0, ε_Z = 0.1") == "# ε_Y = 0.0, ε_Z = 0.1"
  @test shape("3 0.25") != shape("3\t0.25") && shape("") == ""
  @test devs(:uniform, 1, (0.1, 0.2), 3) == ([0.2, 0.2, 0.2], [0.1, 0.1, 0.1])
  w = draw(2, (0.1, 0.2), 3, 7)
  @test w == 2 .* rand(MersenneTwister(hash((9, 0.1, 0.2))), 6) .- 1
  @test devs(:random, 2, (0.1, 0.2), 3; seed = 7) == (0.2 .* w[1:3], 0.1 .* w[4:6])
  @test t0_value(obscase(6, :string)) == -1.0                          # Z1 Z4: (+1)(−1)
  @test t0_value(obscase(5, :string; paulis = [:Z], sites = [1, 3, 5])) == 1.0
  @test t0_value(obscase(2, :string; paulis = [:X, :Z], sites = [2, 1])) == 0.0
  @test t0_value.(obscase.([1, 2, 4, 6], :parities)) == [1.0, -1.0, 1.0, -1.0]
  @test obs_of(obscase(6, :string))[1:3] == (["observable=string"], ["ZIIZII"], "P = Z1 Z4")
  @test obs_of(obscase(2, :string; paulis = [:X, :Z], sites = [2, 1]))[2:3] == (["ZX"], "P = X2 Z1")
  # The mutant layer with the defaults is the spec layer
  εZv, εYv = devs(:random, 1, (0.3, 0.2), 5; seed = 7)
  g, ϕ = kim_spec_circuit(εZv, 1, 5; εY = εYv)
  @test mutant_layer(εZv, εYv, 5) == collect(zip(g, ϕ))
  @test maxabsdiff(mutant_values(εZv, εYv, 3, 5, ["ZXIIY"]), kim_dense_terms(εZv, εYv, 3, 5, ["ZXIIY"])) < 1e-13

  @testset "check_dense on hand-written outputs, with negatives" begin
    base = mktempdir()
    ps = [(0.3, 0.2), (0.0, 0.0)]
    vals = Dict((i, p) => [0.5 * i, 0.25 + p[1], -0.125 * i] for i in 1:2, p in ps)
    kw = (pairs = ps, samples = 2, obs_hdr = PARITY_HDR, ev = "⟨O⟩", want = (i, p) -> vals[(i, p)],
          tmax = 2, random = false, tokens = ["N=4", "t_max=2"])
    good = joinpath(base, "good"); write_fake(good; pairs = ps, samples = 2, vals, obs_hdr = PARITY_HDR, ev = "⟨O⟩")
    r = check_dense(good; kw...)
    @test all(values(r)) && length(r) >= 11
    allok(d; k...) = all(values(check_dense(d; kw..., k...)))
    # One sample: NaN error expected (and the 2-sample file's numbers are rejected)
    one = joinpath(base, "one"); write_fake(one; pairs = ps, samples = 1, vals, obs_hdr = PARITY_HDR, ev = "⟨O⟩")
    @test allok(one; samples = 1)
    @test !allok(good; samples = 1)
    neg(name, f; k...) = @testset "$name" begin
      d = joinpath(base, replace(name, r"\W" => "_")); f(d); @test !allok(d; k...)
    end
    neg("a value off by 1e-9", d -> write_fake(d; pairs = ps, samples = 2, obs_hdr = PARITY_HDR, ev = "⟨O⟩",
        vals = merge(vals, Dict((2, ps[2]) => vals[(2, ps[2])] .+ [0, 0, 1e-9]))))
    neg("pairs swapped", d -> write_fake(d; pairs = reverse(ps), samples = 2, vals, obs_hdr = PARITY_HDR, ev = "⟨O⟩"))
    neg("samples swapped", d -> write_fake(d; pairs = ps, samples = 2, obs_hdr = PARITY_HDR, ev = "⟨O⟩",
        vals = Dict((i, p) => vals[(3 - i, p)] for i in 1:2, p in ps)))
    neg("last layer missing", d -> write_fake(d; pairs = ps, samples = 2, obs_hdr = PARITY_HDR, ev = "⟨O⟩",
        vals = Dict(k => v[1:2] for (k, v) in vals)))
    neg("⟨P⟩ for ⟨O⟩", d -> write_fake(d; pairs = ps, samples = 2, vals, obs_hdr = PARITY_HDR, ev = "⟨P⟩"))
    neg("outdir in the parameter line", d -> write_fake(d; pairs = ps, samples = 2, vals, obs_hdr = PARITY_HDR,
        ev = "⟨O⟩", params = "# N=4 t_max=2 outdir=x "))
    neg("t_max token wrong", d -> write_fake(d; pairs = ps, samples = 2, vals, obs_hdr = PARITY_HDR,
        ev = "⟨O⟩", params = "# N=4 t_max=3 "))
    neg("eps_kim.txt under :uniform", d -> (write_fake(d; pairs = ps, samples = 2, vals, obs_hdr = PARITY_HDR,
        ev = "⟨O⟩"); write(joinpath(d, "eps_kim.txt"), "# N=4 t_max=2\n")))
    neg("profile mean wrong", d -> begin
        write_fake(d; pairs = ps, samples = 2, vals, obs_hdr = PARITY_HDR, ev = "⟨O⟩")
        f = joinpath(d, PROFILE); s = readlines(f)
        k = findlast(l -> startswith(l, "1\t"), s); s[k] = "1\t0.0\t0.0"; write(f, join(s, '\n') * '\n')
      end)
    @test !allok(good; random = true)                     # eps_kim.txt missing under :random
    # skeleton: equal for the same layout, different for another separator or a dropped blank line
    o1 = joinpath(base, "o1"); write_fake(o1; pairs = ps, samples = 2, obs_hdr = PARITY_HDR, ev = "⟨O⟩",
      vals = Dict(k => v .+ 1 for (k, v) in vals), params = "# other params")
    @test skeleton(joinpath(good, FULL)) == skeleton(joinpath(o1, FULL))
    s = readlines(joinpath(good, FULL)); s2 = [replace(l, '\t' => ' ') for l in s]
    @test shape.(s[2:end]) != shape.(s2[2:end])
    @test shape.(s[2:end]) != shape.(filter(!isempty, s)[2:end])
    @test param_value(joinpath(good, FULL), "t_max") == [2.0] && param_value(joinpath(good, FULL), "x") === nothing
    # Multi-byte keys and list values (ε is two bytes)
    pv = joinpath(base, "pv"); write_fake(pv; pairs = ps, samples = 2, vals, obs_hdr = PARITY_HDR, ev = "⟨O⟩",
      params = "# εYs=0.1,-0.25 obs_paulis=X,Z ")
    @test param_value(joinpath(pv, FULL), "εYs") == [0.1, -0.25]
    @test param_value(joinpath(pv, FULL), "obs_paulis") == ["X", "Z"]
  end
end

@testset "dense premises (no script needed)" begin
  @testset "values cases: every mutant is visible in some run (> 1e-3)" begin
    gaps = [mutant_gaps(c, 2c.N, PAIRS_U) for c in VALUE_CASES]
    push!(gaps, mutant_gaps(R7.c, 2R7.c.N, RANDOM_PAIRS; mode = :random, samples = R7.samples, seed = R7.seed))
    push!(gaps, mutant_gaps(R10.c, 2R10.c.N, RANDOM_PAIRS; mode = :random, samples = R10.samples, seed = R10.seed))
    names = sort(collect(keys(first(gaps)[1])))
    @test length(names) == length(MUTANTS) + 4
    for name in names
      caught = maximum(g[name] for (g, _) in gaps)
      caught > 1e-3 || println("mutant not visible: ", name, " (max gap ", caught, ")")
      @test caught > 1e-3
    end
    # The ZZ signs flipped on a periodic chain (N ≥ 3) are the circuit up to a phase, so only
    # N ≤ 2 sees them: the N = 2 case is needed
    @test all(g["ZZ signs"] < 1e-12 for ((g, _), c) in zip(gaps, [VALUE_CASES; R7.c; R10.c]) if c.N >= 3)
    # Every case but the N = 2 parities moves away from its t = 0 value; that one is −1 throughout
    for ((_, moves), c) in zip(gaps, [VALUE_CASES; R7.c; R10.c])
      @test (moves > 0.05) == !(c.N == 2 && c.obs == :parities)
    end
  end
  @testset "random draws matter (N = 7, seed 7; N = 10)" begin
    for R in (R7, R10)
      N, (_, terms, _, _) = R.c.N, obs_of(R.c)
      v(εZv, εYv) = kim_dense_terms(εZv, εYv, 2N, N, terms)
      for p in RANDOM_PAIRS, i in 1:R.samples
        w = draw(i, p, N, R.seed); u, vv = w[1:N], w[N+1:2N]
        ref = v(p[2] .* u, p[1] .* vv)
        @test maxabsdiff(ref, v(p[2] .* u, p[1] .* u)) > 1e-3            # v = u
        @test maxabsdiff(ref, v(p[2] .* vv, p[1] .* u)) > 1e-3           # u ↔ v
        @test maxabsdiff(ref, v(devs(:random, 3 - i, p, N; seed = R.seed)...)) > 1e-3   # other sample
        R.seed == 100 || @test maxabsdiff(ref, v(devs(:random, i, p, N)...)) > 1e-3     # default seed
      end
    end
  end
end

# -- Script runs (slow tier) ------------------------------------------------------------------

if SLOW
@testset "dense_kim.jl (step 5d)" begin
  dir = mktempdir()

  @testset "1. values vs the dense reference, :uniform" begin
    for (k, c) in enumerate(VALUE_CASES)
      args, terms, hdr, ev = obs_of(c)
      script_group("1. N = $(c.N), $hdr") do
        N, tmax = c.N, 2c.N
        out = joinpath(dir, "values_$k")
        code, so, err = run_script(SCRIPT, "N=$N", "t_max=$tmax", pair_args(PAIRS_U)..., args..., "outdir=$out")
        @test code == 0
        code == 0 || (@info "dense_kim.jl failed" c so err; return)
        want = Dict(p => kim_dense_terms(devs(:uniform, 1, p, N)..., tmax, N, terms) for p in PAIRS_U)
        checks = check_dense(out; pairs = PAIRS_U, samples = 1, obs_hdr = hdr, ev, want = (i, p) -> want[p],
          tmax, random = false, tokens = ["N=$N", "t_max=$tmax", "observable=$(c.obs)", "eps_mode=uniform",
                                          "samples=1", "rng_seed=100"])
        fr = full_runs(joinpath(out, FULL))
        checks["t = 0 value $(t0_value(c)) (§2)"] = fr !== nothing &&
          all(isapprox(vals[1], t0_value(c); atol = 1e-12) for (_, rs) in fr for (_, _, vals) in rs)
        test_checks(checks)
      end
    end
  end

  @testset "2. :random" begin
    for R in (R7, R10)
      args, terms, hdr, ev = obs_of(R.c)
      N, tmax = R.c.N, 2R.c.N
      script_group("2. N = $N, rng_seed = $(R.seed), $hdr") do
        out = joinpath(dir, "random_$N")
        seedarg = R.seed == 100 ? String[] : ["rng_seed=$(R.seed)"]
        code, so, err = run_script(SCRIPT, "N=$N", "t_max=$tmax", "eps_mode=random", "samples=$(R.samples)",
          seedarg..., pair_args(RANDOM_PAIRS)..., args..., "outdir=$out")
        @test code == 0
        code == 0 || (@info "dense_kim.jl (random) failed" so err; return)
        want = Dict((i, p) => kim_dense_terms(devs(:random, i, p, N; seed = R.seed)..., tmax, N, terms)
                    for i in 1:R.samples, p in RANDOM_PAIRS)
        checks = check_dense(out; pairs = RANDOM_PAIRS, samples = R.samples, obs_hdr = hdr, ev,
          want = (i, p) -> want[(i, p)], tmax, random = true,
          tokens = ["N=$N", "eps_mode=random", "samples=$(R.samples)", "rng_seed=$(R.seed)"])
        ef = joinpath(out, "eps_kim.txt")
        checks["eps_kim.txt header"] = has_header(ef,
          "[sample i, u_1 … u_N (ε_Z,j = ε_Z·u_j), v_1 … v_N (ε_Y,j = ε_Y·v_j); one block per pair]")
        eb = block_rows(ef)
        checks["eps_kim.txt: one block per pair, rows i w = the spec draw"] =
          [b[1] for b in eb] == pairkey.(RANDOM_PAIRS) &&
          all([row[1] for row in rows] == 1:R.samples &&
              all(row[2:end] == draw(Int(row[1]), p, N, R.seed) for row in rows) for ((_, rows), p) in zip(eb, RANDOM_PAIRS))
        if R === R7
          # Dynamics_kim.jl with the same draw parameters: the same eps_kim.txt below the parameter line
          kout = joinpath(dir, "random_kim_$N")
          code, so, err = run_script(KIM_SCRIPT, "N=$N", "t_max=1", "methods=pp", "pp_thl=1e-14", "eps_mode=random",
            "samples=$(R.samples)", seedarg..., pair_args(RANDOM_PAIRS)..., args..., "outdir=$kout")
          code == 0 || @info "Dynamics_kim.jl (random) failed" so err
          kef = joinpath(kout, "eps_kim.txt")
          checks["eps_kim.txt = Dynamics_kim.jl's below the parameter line"] = code == 0 && isfile(ef) &&
            isfile(kef) && readlines(ef)[2:end] == readlines(kef)[2:end]
        end
        test_checks(checks)
      end
    end
  end

  @testset "3. layout = Dynamics_kim.jl's (methods=pp)" begin
    N, tmax = 4, 3
    ps = [(0.3, 0.2), (0.0, 0.0)]
    for (mode, samples, obsargs) in ((:uniform, 1, ["observable=string", "obs_paulis=Y,Z", "obs_sites=3,1"]),
                                     (:random, 2, ["observable=parities"]))
      script_group("3. $mode, samples = $samples") do
        common = ["N=$N", "t_max=$tmax", "eps_mode=$mode", "samples=$samples", pair_args(ps)..., obsargs...]
        out, kout = joinpath(dir, "layout_$mode"), joinpath(dir, "layout_kim_$mode")
        code, so, err = run_script(SCRIPT, common..., "outdir=$out")
        @test code == 0
        code == 0 || (@info "dense_kim.jl (layout) failed" so err; return)
        code, so, err = run_script(KIM_SCRIPT, common..., "methods=pp", "pp_thl=1e-14", "pp_Pmax=1000000000",
          "outdir=$kout")
        @test code == 0
        code == 0 || (@info "Dynamics_kim.jl (layout) failed" so err; return)
        checks = Dict{String, Bool}()
        kfull, kprof = onefile(kout, r"^evs_kim_pp_[^_]+_full\.txt$"), onefile(kout, r"^evs_kim_pp_[^_]+\.txt$")
        for (mine, theirs) in ((FULL, kfull), (PROFILE, kprof))
          a, b = skeleton(joinpath(out, mine)), theirs === nothing ? nothing : skeleton(theirs)
          ok = a !== nothing && a == b
          ok || @info "layout differs" mine a b
          checks["$mine: lines 2… = Dynamics_kim.jl's, data fields after the first as placeholders"] = ok
        end
        fa, fb = full_runs(joinpath(out, FULL)), full_runs(kfull)
        checks["values = Dynamics_kim.jl methods=pp (1e-10)"] = fa !== nothing && fb !== nothing &&
          length(fa) == length(fb) == 2 && all(length(x[2]) == length(y[2]) == samples &&
            all(maxabsdiff(rx[3], ry[3]) <= 1e-10 for (rx, ry) in zip(x[2], y[2])) for (x, y) in zip(fa, fb))
        if mode == :random
          checks["eps_kim.txt = Dynamics_kim.jl's below the parameter line"] =
            isfile(joinpath(out, "eps_kim.txt")) && isfile(joinpath(kout, "eps_kim.txt")) &&
            readlines(joinpath(out, "eps_kim.txt"))[2:end] == readlines(joinpath(kout, "eps_kim.txt"))[2:end]
        end
        test_checks(checks)
      end
    end
  end

  @testset "4. N = 18" begin
    N = 18
    # dense_kim.jl and Dynamics_kim.jl methods=pp (exact) with `args`: (checks, dense runs, pp runs)
    function vs_pp(name, args)
      out, kout = joinpath(dir, "n18_$name"), joinpath(dir, "n18_kim_$name")
      code, so, err = run_script(SCRIPT, "N=$N", args..., "outdir=$out")
      code == 0 || @info "dense_kim.jl (N = 18, $name) failed" so err
      kcode, kso, kerr = run_script(KIM_SCRIPT, "N=$N", args..., "methods=pp", "pp_thl=1e-14",
        "pp_Pmax=1000000000", "outdir=$kout")
      kcode == 0 || @info "Dynamics_kim.jl (N = 18, $name) failed" kso kerr
      @test code == 0 && kcode == 0
      (code == 0 && kcode == 0) || return nothing
      fa, fb = full_runs(joinpath(out, FULL)), full_runs(onefile(kout, r"^evs_kim_pp_[^_]+_full\.txt$"))
      ok = fa !== nothing && fb !== nothing && length(fa) == length(fb) &&
        all(length(x[2]) == length(y[2]) == 1 && maxabsdiff(x[2][1][3], y[2][1][3]) <= 1e-10 for (x, y) in zip(fa, fb))
      ok || @info "N = 18 values differ from PP" name fa fb
      return Dict("$name: values = Dynamics_kim.jl methods=pp (1e-10)" => ok), fa, fb
    end
    script_group("4. Clifford point (0, 0), t_max = 36") do
      for (name, obs) in (("parities", ["observable=parities"]), ("Z1 Z2", ["observable=string", "obs_sites=1,2"]))
        res = vs_pp(name, ["t_max=36", "εYs=0", "εZs=0", obs...])
        res === nothing && continue
        checks, fa, _ = res
        checks["$name: values in {−1, 0, 1} at every layer"] = fa !== nothing &&
          all(any(isapprox(x, y; atol = 1e-10) for y in (-1, 0, 1)) for x in fa[1][2][1][3])
        checks["$name: 37 values (layers 0 … 36)"] = fa !== nothing && length(fa[1][2][1][3]) == 37
        test_checks(checks)
      end
    end
    script_group("4. non-Clifford Y1, t_max = 4") do
      res = vs_pp("Y1", ["t_max=4", pair_args([(0.2, 0.3), (-0.25, 0.1)])..., "observable=string",
                         "obs_sites=1", "obs_paulis=Y"])
      res === nothing && return
      checks, _, fb = res
      # Premise from the reference: the values are not trivially zero
      checks["PP reference not trivial (some |⟨Y1⟩| > 0.01)"] = fb !== nothing &&
        any(maximum(abs, b[2][1][3]) > 0.01 for b in fb)
      test_checks(checks)
    end
    script_group("4. translation by two, uniform (0.2, 0.3)") do
      vals = Dict{Int, Vector{Float64}}()
      for j in (1, 2, 3)
        out = joinpath(dir, "n18_Z$j")
        code, so, err = run_script(SCRIPT, "N=$N", "t_max=6", "εYs=0.2", "εZs=0.3", "observable=string",
          "obs_sites=$j", "obs_paulis=Z", "outdir=$out")
        @test code == 0
        code == 0 || (@info "dense_kim.jl (N = 18, Z$j) failed" so err; return)
        fr = full_runs(joinpath(out, FULL))
        @test fr !== nothing && length(fr) == 1 && length(fr[1][2]) == 1
        (fr !== nothing && length(fr) == 1) || return
        vals[j] = fr[1][2][1][3]
      end
      @test length(vals[1]) == 7
      @test maxabsdiff(vals[1], vals[3]) <= 1e-10                # ⟨Z1⟩ = ⟨Z3⟩ (§2, even N)
      @test maxabsdiff(vals[1], vals[2]) > 1e-3                  # negative: ⟨Z1⟩ ≠ ⟨Z2⟩
      @test maximum(abs, vals[1][2:end] .- vals[1][1]) > 1e-3    # ⟨Z1⟩ moves
    end
  end

  @testset "5. defaults" begin
    script_group("5. no arguments: output/Dynamics_kim_dense_parities, Dynamics_kim.jl's defaults") do
      wd = mktempdir(dir)
      code, so, err = run_script(SCRIPT; dir = wd)
      o = joinpath(wd, "output", "Dynamics_kim_dense_parities")
      ok = code == 0 && isdir(joinpath(wd, "output")) &&
        readdir(joinpath(wd, "output")) == ["Dynamics_kim_dense_parities"] && isfile(joinpath(o, FULL))
      ok || @info "dense_kim.jl with no arguments" code so err
      @test ok
      ok || return
      # Dynamics_kim.jl's defaults, from a run with cheap PP settings only (pp_thl = 0.9
      # keeps almost nothing; pp_Pmax = 2 stops at layer 1 or never binds)
      kwd = mktempdir(dir)
      code, so, err = run_script(KIM_SCRIPT, "methods=pp", "pp_thl=0.9", "pp_Pmax=2"; dir = kwd)
      ko = joinpath(kwd, "output", "Dynamics_kim_parities")
      @test code == 0 && isdir(ko)
      (code == 0 && isdir(ko)) || (@info "Dynamics_kim.jl defaults run failed" so err; return)
      kfile = joinpath(ko, "runs_kim.txt")
      defaults = Dict(k => param_value(kfile, k) for k in
        ("N", "t_max", "εYs", "εZs", "observable", "obs_sites", "obs_paulis", "eps_mode", "samples", "rng_seed"))
      @test all(v !== nothing for v in values(defaults))
      for k in sort(collect(keys(defaults)))
        v = defaults[k]
        @testset "$k" begin
          @test param_value(joinpath(o, FULL), k) == v
          @test param_value(joinpath(o, PROFILE), k) == v
        end
      end
      N, tmax = Int(only(defaults["N"])), Int(only(defaults["t_max"]))
      pairs = collect(zip(defaults["εYs"], defaults["εZs"]))
      @test defaults["observable"] == ["parities"] && defaults["eps_mode"] == ["uniform"]
      @test length(pairs) >= 3
      idx = unique([1, cld(length(pairs), 2), length(pairs)])
      want = Dict(pairs[k] => kim_dense_terms(devs(:uniform, 1, pairs[k], N)..., tmax, N, parity_terms(N)) for k in idx)
      fr = full_runs(joinpath(o, FULL))
      @test fr !== nothing && [b[1] for b in fr] == pairkey.(pairs)
      fr === nothing && return
      for k in idx
        @test length(fr[k][2]) == 1 && maxabsdiff(fr[k][2][1][3], want[pairs[k]]) <= 1e-10
      end
      @test has_header(joinpath(o, FULL), "[layer, ⟨O⟩ ($PARITY_HDR); one block per run (# sample r), one set per pair]")
      @test !isfile(joinpath(o, "eps_kim.txt"))
    end
    script_group("5. observable=string, no outdir: output/Dynamics_kim_dense") do
      wd = mktempdir(dir)
      code, so, err = run_script(SCRIPT, "N=4", "t_max=1", "εYs=0.1", "εZs=0.2", "observable=string"; dir = wd)
      o = joinpath(wd, "output", "Dynamics_kim_dense")
      ok = code == 0 && isdir(joinpath(wd, "output")) && readdir(joinpath(wd, "output")) == ["Dynamics_kim_dense"]
      ok || @info "dense_kim.jl observable=string, default outdir" code so err
      @test ok
      ok || return
      want = kim_dense_terms(devs(:uniform, 1, (0.1, 0.2), 4)..., 1, 4, string_terms(4, [:Z, :Z], [1, 3]))
      test_checks(check_dense(o; pairs = [(0.1, 0.2)], samples = 1, obs_hdr = "P = Z1 Z3", ev = "⟨P⟩",
        want = (i, p) -> want, tmax = 1, random = false, tokens = ["observable=string"]))
    end
  end

  script_group("6. parallel runs: byte-identical outputs at -t 1 and -t 3") do
    args = ["N=8", "t_max=6", "eps_mode=random", "samples=3", pair_args([(0.3, 0.3), (0.0, 0.0), (0.1, 0.2)])...]
    texts = Dict{Int, Dict{String, String}}()
    for n in (1, 3)
      out = joinpath(dir, "threads_$n")
      code, so, err = run_script(SCRIPT, args..., "outdir=$out"; threads = n)
      @test code == 0
      code == 0 || (@info "dense_kim.jl at -t $n failed" so err; return)
      texts[n] = Dict(f => read(joinpath(out, f), String) for f in readdir(out))
    end
    files = sort(collect(keys(texts[1])))
    @test FULL in files && PROFILE in files && "eps_kim.txt" in files
    @test sort(collect(keys(texts[3]))) == files
    diff = [f for f in files if get(texts[3], f, nothing) != texts[1][f]]
    isempty(diff) || @info "files that differ at -t 3 from -t 1" diff
    @test isempty(diff)
    fr = full_runs(joinpath(dir, "threads_1", FULL))
    @test fr !== nothing && length(fr) == 3 && all(length(b[2]) == 3 for b in fr)
  end

  @testset "7. refused before any output" begin
    N = 6
    refusals = [
      ("N = 0", r"\bN\b", ["N=0"]),
      ("N = -1", r"\bN\b", ["N=-1"]),
      ("uniform with samples = 2", r"samples", ["eps_mode=uniform", "samples=2"]),
      ("samples = 0 (random)", r"samples", ["eps_mode=random", "samples=0"]),
      ("unknown eps_mode", r"eps_mode", ["eps_mode=gaussian"]),
      ("t_max = 0", r"t_max", ["t_max=0"]),
      ("εYs, εZs of different lengths", r"ε[YZ]s", ["εYs=0,0.1", "εZs=0.1"]),
      ("εYs empty", r"εYs", ["εYs=", "εZs=0.1"]),
      ("εZs empty", r"εZs", ["εYs=0.1", "εZs="]),
      ("both empty", r"ε[YZ]s", ["εYs=", "εZs="]),
      ("repeated pair", r"ε[YZ]s|[Pp]air", ["εYs=0.1,0.2,0.1", "εZs=0.2,0.3,0.2"]),
      ("observable = z", r"observable", ["observable=z"]),
      ("observable = x", r"observable", ["observable=x"]),
      ("obs_sites empty", r"obs_sites", ["observable=string", "obs_sites="]),
      ("obs_sites repeated", r"obs_sites", ["observable=string", "obs_sites=2,2"]),
      ("obs_sites 0", r"obs_sites", ["observable=string", "obs_sites=0,2"]),
      ("obs_sites N + 1", r"obs_sites", ["observable=string", "obs_sites=1,$(N + 1)"]),
      ("obs_paulis with I", r"obs_paulis", ["observable=string", "obs_paulis=I,Z"]),
      ("obs_paulis lower case", r"obs_paulis", ["observable=string", "obs_paulis=z,z"]),
      ("obs_paulis of length 3, two sites", r"obs_paulis", ["observable=string", "obs_paulis=Z,Z,Z"]),
      ("N = 1, default obs_sites [1, 1] under :string", r"obs_sites", ["N=1", "observable=string"])]
    script_group("7. refusals") do
      for (k, (name, pattern, args)) in enumerate(refusals)
        @testset "$name" begin
          Nargs = any(startswith("N="), args) ? String[] : ["N=$N"]
          test_refused(joinpath(dir, "refused_$k"), pattern, Nargs..., "t_max=2", args...)
        end
      end
    end
  end
end
end
