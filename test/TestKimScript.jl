# Kicked Ising, script level: Dynamics_kim.jl against test/CONVENTIONS.md §2 "Kicked Ising"
# (KIM pairs plan, step 2; spec of 2026-12-03). The script runs small, in child processes on
# the root environment, and its output files are checked against the spec, the dense
# reference and, for the resources (Pauli strings, bond dimensions, CAMPS-PP switches), the
# tested drivers run on the spec circuit. Runs are (pair, method, sample i); r = i.
#
# Script runs (slow tier):
#   1. Pairs, `:uniform`, budgets that can't bind: N = 6, t_max = 8, all five methods,
#      pairs (ε_Y, ε_Z) = (0.2, 0.3), (0, 0.3), (0.3, 0), (0, 0) (zipped, not sorted in either
#      list; a product of the lists would give 16 blocks), observable Z1 Z4
#      (`observable=string`; every run that checks Z1 Z4 passes it, since the default is
#      `:parities` from 2026-12-07).
#      - blocks `# ε_Y = <ε_Y>, ε_Z = <ε_Z>` in pair order in every file; runs_kim.txt rows
#        `r i`; layers_kim_<m>.txt rows `r t_max 0`; layers_kim.txt x columns ε_Y ε_Z, then
#        the 7 statistics per method; headers with `P = Z1 Z4`;
#      - every method's per-run values = dense of the spec circuit with both deviations (so
#        ε_Y = 0 is the old circuit at ε = ε_Z, and a swapped ε_Y/ε_Z fails: the premises
#        show (0.3, 0) ≠ (0, 0.3) and (0.2, 0.3) ≠ its swap);
#      - `:campssrcpp` (χ = 4, default campssrcpp_hardcap = true): switch gate = the
#        reference's (the spec's campssrc with χmax = χ and the hard cap, rebuilt by
#        `hardcap_reference`), inside a layer for the active pairs, and n_gates at (0, 0); its
#        bd, NP, PW and PC `_full` files = the reference's, NP/PW/PC padded (missing before
#        the last layer the CAMPS part recorded, the hand-over entry there: the layer before
#        the switch layer). Under the hard cap χ = 2, 4, 8 switch at different gates (premise),
#        so a script passing campspp_χ (2) to `:campssrcpp` is caught here; without it (as
#        before the hard-cap plan) campssrc's bond dimension jumps from 1 to 8 at a layer end
#        and every χ in 2 … 8 switches at the same layer, which run 4 still covers (campspp_χ,
#        not passed there, is at its default, 128 since c37284b; any χ ≥ 16 never switches
#        there);
#      - (0, 0) consequences: PP keeps one string at every layer; neither CAMPS-PP switches;
#      - no timing files, no log files, no eps_kim.txt (`:uniform`);
#      - DW files (step 6): for exactly `:camps` and `:campssrcpp`, the
#        bd layout with `bond dim.` → `discarded weight`, `_full` values = the references' w.
#   2. Budgets that bind, from the references (PP, CAMPS-PP and `:campssrcpp`: strings after
#      the switch; CAMPS: bond dimension; MPS: `maxlinkdim` of unstopped runs on the first l
#      layers): each run stops at the first layer whose value is ≥ its budget (s = 1), or on
#      the cap (s = 0); the
#      resource `_full` files are the reference's cut at the stop layer; the `:campssrcpp`
#      switch file rows `r s_switch s`. Negative: some run's value at its stop equals the
#      budget (a `>` rule stops later). 2b: budgets reached exactly on a lowered cap
#      (all five methods; exact PP counts saturate before t_max = 8) give s = 1. 2c: camps_χmax ≠ mps_χmax chosen so
#      that either method on the other's budget stops elsewhere.
#   3. `:random`, samples = 2, pairs (0.3, 0.2), (0.1, 0.2) (same ε_Z): eps_kim.txt rows
#      `i u v` with w = 2 .* rand(MersenneTwister(hash((rng_seed + i, εY, εZ))), 2N) .- 1,
#      u = w[1:N], v = w[N+1:2N]; per-run values = dense with ε_Z,j = ε_Z·u_j, ε_Y,j = ε_Y·v_j
#      (premises: v = u, u ↔ v swapped, or another sample's draw give other values); PP at
#      pp_thl = 1e-4 with a binding pp_Pmax so the samples stop at different layers (ragged
#      profile, NaN rules).
#   4. Settings of unselected methods are not refused; `campssrcpp_χ = 1` is accepted and
#      switches after gate 1 (hard cap; KIM gate 1 is not a layer end), also at (0, 0).
#   5. Refusals before any output (nonzero exit, stderr names the parameter, outdir absent).
#   6. Wall time: `run_walltime = 1e-9` with pp_Pmax = 2: every run stops at layer 1 with
#      s = 2, except PP where 2 strings are reached at layer 1 (s = 1); with t_max = 1, s = 0
#      instead of 2. Values = dense at layers 0, 1; `:campssrcpp` switch rows `r L L` (PP not
#      started after a wall-time stop of the CAMPS part); CAMPS-PP's switch gate is the
#      reference's if it falls inside layer 1, else L.
#   7. `observable = :parities`: N = 6, all methods, pairs (0.2, 0.3), (0, 0): values = dense
#      of X^⊗N + Y^⊗N + Z^⊗N, t = 0 value −1 (N = 6), PP starts from 3 strings, PP ≤ 3 strings
#      at (0, 0); linearity: the sum of three `:string` runs (obs_paulis = X, Y, Z on 1…N)
#      equals it (negative: any two of the three don't); N = 4: t = 0 value +1, default outdir
#      output/Dynamics_kim_parities, `obs_sites=1,1` accepted. `:string` (`observable=string`)
#      default outdir output/Dynamics_kim. No observable, no outdir (§2, 2026-12-07): writes
#      only to output/Dynamics_kim_parities, header O, values = dense of the parity sum, and
#      the parameter line has observable=parities campssrcpp_χ=128 campssrcpp_thl=1.0e-8
#      campssrcpp_Pmax=100000000 campssrcpp_hardcap=true (the defaults §2 states).
#   8. `:string` cases at N = 8, pairs (0, 0), (0, 0.3): X5 Z3 Y2, the same pairs reordered
#      (same values), the broadcast Y parity (as before the pairs plan; ε_Y = 0).
#   9. Parallel runs: one run at -t 1, 2, 4 (all methods, two pairs, `:random`, samples = 3,
#      binding budgets): every output file byte-identical across thread counts.
#  10. `:campssrcpp` with campssrcpp_χ = 8, campssrcpp_camps_thl = 1e-2, campssrcpp_crit =
#      entangle, campssrcpp_strat = brickwork (the `:camps` settings at their defaults, which
#      equal campssrcpp's defaults, so runs 1–9 can't tell the two sets apart; χ = 8 and
#      1e-2 so that the threshold matters also under the hard cap, which at χ = 4 switches
#      before 1e-3 truncates anything; under the hard cap a mid-layer check fires while the
#      run is flagged as truncated): values, bond
#      dimensions, PP counts and switches = the reference with these settings (truncating;
#      same operations on the same inputs, so 1e-10 still holds); premises: putting back any
#      one of the three at the `:camps` value changes the bond dimensions or the values.
#  11. `campssrcpp_hardcap = false` (hard-cap plan): the run-1 settings with `:campssrcpp` only
#      give the reference without the hard cap (switches at layer ends; values = dense; bd,
#      NP, PW, PC files); premise: it differs from the default's for some pair.
#      Refusal of a `campssrcpp_hardcap` that is not a Bool: in run 5. The parameter line of
#      every output file names `campssrcpp_hardcap=<v>`: true in runs 1 and 2c (no
#      `:campssrcpp`), false in run 11 and in run 4's `:pp` run.
#  12. Normalised values (hard-cap plan step 6, spec of 2026-12-07): `:camps` and `:campssrcpp`
#      at camps_thl = campssrcpp_camps_thl = 1e-2 (truncating), run-10 pairs, t_max = 6,
#      campssrcpp_χ = 8: values = the normalised references (premises: they differ from the
#      unnormalised ones in both methods and in PP's part, and w > 1e-3), bd `_full` and the
#      switch file = the references', DW files, no `normalized` token in the parameter lines.
#
# The `:camps` and `:campssrcpp` references follow the drivers' default (`normalized = true`).
# In the exact regime normalised and unnormalised values agree within 1e-10; in run 10
# (truncating) they don't, so run 10 checks the normalised `:campssrcpp` values too.
#
# Exact regime (§6, 1e-10): mps_thl = 1e-15; pp_thl = campspp_thl = campssrcpp_thl = 1e-14 (they
# must be > 0: PP takes the Clifford gates as generic rotations, whose cos(π/2) ≈ 6e-17
# branches only a positive threshold removes); camps_thl and campssrcpp_camps_thl at their
# default 1e-12 (except campssrcpp_camps_thl in run 10).
#
# Not checked (the spec leaves them open): the threshold tag in the evs_kim_* names (only
# that the full and profile files share it), the non-full and `_peak` resource files,
# the resource-file headers, the progress lines, the log line counting the s = 2 runs, and
# the cross-check between methods; the PW/PC files of `:campspp` and `:pp`. Not covered: a deadline that passes mid-run, and that the
# deadline is taken when a run starts rather than when it is scheduled (timing-dependent).
#
# Output layouts the spec leaves open, as assumed here:
#   - the full files as save_full_samples writes them: `# sample <r>` per run (`# run <r>`
#     accepted), then `layer<TAB>value` rows, layers without a value left out;
#   - runs_kim.txt: one table of rows `r i` (no pair blocks);
#   - eps_kim.txt rows at full (round-trip) precision;
#   - CAMPS-PP's switch file rows `r s_switch k s` (as before);
#   - the PW and PC `_full` files of `:campssrcpp` written at full precision (compared to
#     1e-12 relative), with the padded layers left out as in NP;
#   - block labels are recognised as `# <ε_Y|ε_Z|ε|eps|n|p|μ> = …` lines.
#
# Tiers: the helper and dense-reference checks run in the fast tier; the driver references
# and the script runs only in the slow tier.
#   STABSANDWICH_SLOW=1 julia --project=. -t 2 test/TestKimScript.jl   (or test/runtests.jl)
#
# STABSANDWICH_SCRIPT_DIR (default: the repository root) points the runs at another copy of
# the script, and STABSANDWICH_KIM_GROUPS (e.g. "1,6") runs only the script groups with those
# numbers; both are for scratch mutant runs, not used by the suite.

using Test
using Random: MersenneTwister
using Statistics: mean, std, quantile
using LinearAlgebra: BLAS

const ROOT = dirname(@__DIR__)
const SCRIPT_DIR = get(ENV, "STABSANDWICH_SCRIPT_DIR", ROOT)
const SCRIPT = "Dynamics_kim.jl"
const SLOW = get(ENV, "STABSANDWICH_SLOW", "") != ""

isdefined(@__MODULE__, :DenseReference) ||
  include(joinpath(ROOT, "CampsPP", "test", "DisentangleCAMPS", "DenseReference.jl"))
const DR = DenseReference
include(joinpath(ROOT, "CampsPP", "test", "KimSpec.jl"))

# The drivers, for the resource references (bond dimensions, Pauli-string counts, switches)
using CampsPP, ITensors, ITensorMPS
import PauliPropagation as pp
BLAS.set_num_threads(1)                         # as the script (blas_threads = 1)
# The hard cap rebuilt from the spec (`hardcap_reference`), for the `:campssrcpp` reference
include(joinpath(ROOT, "CampsPP", "test", "HardCapSpec.jl"))

"The default of `campssrcpp_hardcap` (§2), used by the `:campssrcpp` references of default runs."
const SRCPP_DEFAULT_HC = true

include(joinpath(@__DIR__, "KimScriptHelpers.jl"))   # run_script, parsing, §2 draws and observables, kim_dense_terms, check_param_tokens

const ONLY_GROUPS = split(get(ENV, "STABSANDWICH_KIM_GROUPS", ""), ',', keepempty = false)

"A group of script runs (gated on the new script in step 2; the gate was removed in step 4)."
function script_group(f, name)
  isempty(ONLY_GROUPS) || match(r"^\d+", name).match in ONLY_GROUPS || return
  @testset "$name" begin
    f()
  end
end

"""
Stop of a run whose value at layer l is `vals[l]` (a Dict; layers without a value absent) with
budget B and cap tmax: (first layer ≥ 1 with value ≥ B, 1), or (tmax, 0) if there is none.
"""
function predicted_stop(vals, B, tmax)
  ls = sort([l for (l, v) in vals if 1 <= l <= tmax && v >= B])
  return isempty(ls) ? (tmax, 0) : (first(ls), 1)
end

# -- Driver references ----------------------------------------------------------------------

"The spec circuit as `pp.PauliRotation`s and phases (independent of `kicked_ising_circuit`)."
function spec_rotations(εZv, εYv, t, N)
  strings, phases = kim_spec_circuit(εZv, t, N; εY = εYv)
  rots = map(strings) do s
    qs = [j for j in 1:N if s[j] != 'I']
    pp.PauliRotation([Symbol(s[j]) for j in qs], qs)
  end
  return rots, phases
end

"The PP sum Σ 1.0·P over IXYZ strings `terms`."
function pp_sum(N, terms)
  O = pp.PauliSum(N)
  for P in terms
    qs = [j for j in 1:N if P[j] != 'I']
    O += pp.PauliString(N, [Symbol(P[j]) for j in qs], qs, 1.0)
  end
  return O
end

const BUDGET_NAME = Dict("campssrcpp" => "campssrcpp_Pmax", "campspp" => "campspp_Pmax",
                         "camps" => "camps_χmax", "mps" => "mps_χmax", "pp" => "pp_Pmax")
const METHODS_ALL = ["campssrcpp", "campspp", "camps", "mps", "pp"]

"""
References of one run (deviation vectors εZv, εYv; observable `terms`) from the tested drivers
on the spec circuit, budgets not binding: per method a NamedTuple with `stopvals` (layer =>
value that decides its budget stop), `res` (kind => Dict layer => value, as the `_full`
resource files hold it) and `switch` (CAMPS-PP: the last CAMPS gate, n_gates if it never
switched). `:campssrcpp` = the spec's campssrc with χmax = χ, the hard cap `srcpp_hardcap`
(the script's `campssrcpp_hardcap`) and the CAMPS-part settings `srcpp_*` (the script's
`campssrcpp_camps_thl`, `_crit`, `_strat`), rebuilt by `hardcap_reference` (HardCapSpec.jl),
then the tested PP continuation from its state (§2); its tuple also holds `evs`, the values
at layers 0 … t_max, its `res` also the PW and PC entries (padded as NP), and `stop` (:end,
:record or :mid: a switch inside a layer) and `flagged` (mid-layer checks while flagged as
truncated).

Normalised values (§2 "Normalised values", 2026-12-07; hard-cap plan step 6): `:camps` and
`:campssrcpp` use the drivers' default, so the references normalise by default: the CAMPS part by `hardcap_reference`, PP's values
divided by ⟨ψ_switch|ψ_switch⟩. `:camps` and `:campssrcpp` also hold `discw` (layer => w, the
CAMPS part's discarded weight, as the DW `_full` files hold it), and `:camps` its values `evs`
(the spec's campssrc by `hardcap_reference` without the hard cap or a budget). `discw` is kept
out of `res`, so the premises comparing `res` don't see rounding-level differences of w.
"""
function method_refs(εZv, εYv, terms; N, tmax, methods = METHODS_ALL, campspp_χ, campssrcpp_χ,
                     thl_pp = 1e-14, camps_thl = 1e-12, camps_crit = :chi3, camps_strat = :snake,
                     mps_thl = 1e-15, srcpp_camps_thl = 1e-12, srcpp_crit = :chi3,
                     srcpp_strat = :snake, srcpp_hardcap = SRCPP_DEFAULT_HC,
                     normalized = true)
  g, ϕ = spec_rotations(εZv, εYv, tmax, N)
  L = kim_spec_L(N)
  le = [L * l for l in 1:tmax]
  neel = kim_neel(N)
  O = pp_sum(N, terms)
  big = typemax(Int)
  out = Dict{String, Any}()
  # CAMPS-PP lists: CAMPS bond dims at layers 0 … l_c, then PP counts at l_c (hand-over), l_c + 1, …
  composed(bds, nt, s_switch) = begin
    lc = length(bds) - 1
    np = Dict(lc + k - 1 => nt[k] for k in eachindex(nt))
    (stopvals = Dict(l => v for (l, v) in np if l > lc), switch = s_switch,
     res = Dict("bd" => Dict(l - 1 => bds[l] for l in eachindex(bds)), "NP" => np))
  end
  if "pp" in methods
    _, _, nt = pauliprop_circuit_dynamics(neel, g, ϕ, thl_pp, big, O; layer_ends = le, track = true)
    d = Dict(l => nt[l + 1] for l in 0:tmax)
    out["pp"] = (stopvals = d, res = Dict("NP" => d), switch = nothing)
  end
  if "campspp" in methods
    _, _, bds, nt, _, _, s_switch, _ = campspp_circuit_dynamics(computationalcamps(N, neel),
      campspp_χ, thl_pp, big, g, ϕ, O; layer_ends = le, track = true)
    out["campspp"] = composed(bds, nt, s_switch)
  end
  if "campssrcpp" in methods
    c = hardcap_reference(computationalcamps(N, neel), g, ϕ, srcpp_camps_thl, O; χmax = campssrcpp_χ,
      criterion = srcpp_crit, strategy = srcpp_strat, layer_ends = le, hardcap = srcpp_hardcap, normalized)
    _, evp, nt, pw, pc = pauliprop_circuit_dynamics(c.ψ, c.s, g, ϕ, thl_pp, big, O; layer_ends = le, track = true)
    normalized && (evp = evp ./ LinearAlgebra.norm(c.ψ)^2)
    base = composed(c.bonddims, nt, c.s)
    lc = length(c.bonddims) - 1                  # PW, PC padded as NP: hand-over entry at layer lc
    res = merge(base.res, Dict("PW" => Dict(lc + k - 1 => pw[k] for k in eachindex(pw)),
                               "PC" => Dict(lc + k - 1 => pc[k] for k in eachindex(pc))))
    out["campssrcpp"] = (stopvals = base.stopvals, switch = c.s, res,
                         evs = Float64.([c.evs; real.(evp)]), stop = c.stop, flagged = c.flagged,
                         discw = Dict(l - 1 => c.discw[l] for l in eachindex(c.discw)))
  end
  if "camps" in methods
    _, _, _, bds = campssrc_circuit_dynamics(computationalcamps(N, neel), g, ϕ, camps_thl, O;
      criterion = camps_crit, strategy = camps_strat, layer_ends = le, track = true)
    d = Dict(l - 1 => bds[l] for l in eachindex(bds))
    c = hardcap_reference(computationalcamps(N, neel), g, ϕ, camps_thl, O; χmax = nothing, hardcap = false,
      criterion = camps_crit, strategy = camps_strat, layer_ends = le, normalized)
    out["camps"] = (stopvals = d, res = Dict("bd" => d), switch = nothing, evs = c.evs,
                    discw = Dict(l - 1 => c.discw[l] for l in eachindex(c.discw)))
  end
  if "mps" in methods
    mps0 = MPS(ComplexF64, siteinds("Qubit", N), [j in neel ? "1" : "0" for j in 1:N])
    d = Dict(l => maxlinkdim(first(mps_circuit_dynamics(mps0, g[1:L*l], ϕ[1:L*l], mps_thl, O,
                nothing; layer_ends = [L * l]))) for l in 1:tmax)
    out["mps"] = (stopvals = d, res = Dict{String, Any}(), switch = nothing)
  end
  return out
end

# -- Checks ---------------------------------------------------------------------------------

"""
Checks on the output directory `dir` of a run with cap `tmax`: labels, absent timing and log
files, runs table, stop layers (against `stops(m, pair, r)`, an expected `(l, s)` or
`nothing`), headers with `obs_hdr` (`P = <label>` or the parity label) and `ev` (⟨P⟩ or
⟨O⟩), per-run values against `dense(i, pair)` (t_max + 1 values) for `dense_methods`,
profile means and errors over the runs that recorded each layer, the summary table.
Returns `(checks, stops_read)`: a Dict of named Bools, and `Dict((m, pair) => [(r, l, s), …])`.
"""
function check_run(dir; methods, pairs, samples, obs_hdr, ev, dense, stops,
                   dense_methods = methods, tmax)
  r = Dict{String, Bool}()
  keys_ = pairkey.(pairs)
  stops_read = Dict{Tuple{String, Tuple{Float64, Float64}}, Vector{NTuple{3, Int}}}()

  files = filter(f -> endswith(f, ".txt"), readdir(dir))
  r["no timing files (comptime/gctime)"] = !any(f -> occursin(r"comptime|gctime", f), readdir(dir))
  r["no log files"] = !any(f -> occursin(r"_log\.txt$", f), readdir(dir))
  labels = [(f, l) for f in files for l in label_lines(joinpath(dir, f))]
  r["some files have pair blocks"] = length(unique(first.(labels))) >= 3 * length(methods)
  r["every label is # ε_Y = <ε_Y>, ε_Z = <ε_Z> (no μ)"] =
    all(occursin(LABEL_RE, l) for (_, l) in labels) && !any(occursin("μ", l) for (_, l) in labels)
  r["blocks in pair order"] = all(begin
      bs = [b[1] for b in pair_blocks(joinpath(dir, f))]
      isempty(bs) || bs == keys_
    end for f in files)

  runs = joinpath(dir, "runs_kim.txt")
  r["runs_kim.txt header [run, sample, observable $obs_hdr]"] =
    has_header(runs, "[run, sample, observable $obs_hdr]")
  r["runs_kim.txt rows r i, r = i"] = isfile(runs) &&
    [parse.(Int, f) for f in datarows(readlines(runs))] == [[i, i] for i in 1:samples]

  ls_of = Dict{Tuple{String, Tuple{Float64, Float64}}, Vector{Float64}}()
  for m in methods
    lf = joinpath(dir, "layers_kim_$m.txt")
    r["$m: layers_kim_$m.txt header"] = has_header(lf, "[run, stop layer l, s (1 = budget " *
      "$(BUDGET_NAME[m]) reached at l, 0 = stopped on the cap t_max, 2 = stopped on the wall " *
      "time run_walltime); one block per pair]")
    lb = block_rows(lf)
    r["$m: layers_kim_$m.txt, one block per pair, rows r l s"] = [b[1] for b in lb] == keys_ &&
      all([Int(row[1]) for row in rows] == 1:samples && all(length(row) == 3 for row in rows) for (_, rows) in lb)
    r["$m: layers_kim_$m.txt, one block per pair, rows r l s"] || continue
    for ((_, rows), p) in zip(lb, pairs)
      stops_read[(m, p)] = [Tuple(Int.(row)) for row in rows]
      ls_of[(m, p)] = [row[2] for row in rows]
    end
    r["$m: 1 ≤ l ≤ t_max; s = 0 only at t_max; s = 2 only before t_max"] = all(
      1 <= l <= tmax && s in (0, 1, 2) && (s != 0 || l == tmax) && (s != 2 || l < tmax)
      for p in pairs for (_, l, s) in stops_read[(m, p)])
    r["$m: stop layers as predicted"] = all(begin
        want = stops(m, p, rr)
        want === nothing || want == (l, s)
      end for p in pairs for (rr, l, s) in stops_read[(m, p)])

    full = onefile(dir, Regex("^evs_kim_$(m)_[^_]+_full\\.txt\$"))
    prof = onefile(dir, Regex("^evs_kim_$(m)_[^_]+\\.txt\$"))
    r["$m: one full file, one profile file"] = full !== nothing && prof !== nothing
    (full === nothing || prof === nothing) && continue
    r["$m: full and profile files have the same tag"] =
      basename(full) == replace(basename(prof), r"\.txt$" => "_full.txt")
    r["$m: full-file header"] = has_header(full,
      "[layer, $ev ($obs_hdr); one block per run (# sample r), one set per pair]")
    r["$m: profile header"] = has_header(prof,
      "[layer, mean $ev, std. err., over the runs that recorded the layer, $obs_hdr; one block per pair]")
    fr = full_runs(full)
    r["$m: full file parses, one block per pair, every run"] = fr !== nothing &&
      [b[1] for b in fr] == keys_ && all(length(b[2]) == samples for b in fr)
    r["$m: full file parses, one block per pair, every run"] || continue
    r["$m: each run recorded at layers 0 … l"] = all(
      layers == 0:stops_read[(m, p)][k][2] for ((_, rs), p) in zip(fr, pairs) for (k, (_, layers, _)) in enumerate(rs))
    # What ran: run r = sample i = r; its values are the dense ones of that sample and pair
    if m in dense_methods
      errs = [maxabsdiff(vals, dense(rr, p)[1:min(end, length(vals))])
              for ((_, rs), p) in zip(fr, pairs) for (rr, _, vals) in rs]
      ok = !isempty(errs) && maximum(errs) <= 1e-10
      ok || println("  $m: max |value − dense| = ", maximum(errs; init = -1.0))
      r["$m: per-run values = dense for the run's (sample, pair)"] = ok
    end
    pb = block_rows(prof)
    r["$m: profile = mean, std. err. over the runs that recorded each layer"] =
      [b[1] for b in pb] == keys_ && all(begin
        deepest = maximum(length(vals) - 1 for (_, _, vals) in rs)
        length(rows) == deepest + 1 && all(begin
            row = rows[l + 1]
            xs = [vals[l + 1] for (_, _, vals) in rs if length(vals) > l]
            length(row) == 3 && row[1] == l &&
              same(row[2:3], [isempty(xs) ? NaN : mean(xs), length(xs) < 2 ? NaN : std(xs) / sqrt(length(xs))])
          end for l in 0:deepest)
      end for ((_, rows), (_, rs)) in zip(pb, fr))
  end

  # Summary: x columns ε_Y ε_Z, then per method the 7 statistics of the stop layers
  sf = joinpath(dir, "layers_kim.txt")
  rows = isfile(sf) ? [parse.(Float64, row) for row in datarows(readlines(sf))] : []
  r["layers_kim.txt: x columns ε_Y ε_Z in pair order, 2 + 7·$(length(methods)) fields"] =
    [Tuple(row[1:2]) for row in rows] == [Float64.(p) for p in pairs] &&
    all(length(row) == 2 + 7 * length(methods) for row in rows)
  if r["layers_kim.txt: x columns ε_Y ε_Z in pair order, 2 + 7·$(length(methods)) fields"] &&
      all(haskey(ls_of, (m, p)) for m in methods, p in pairs)
    r["layers_kim.txt: per method, the 7 statistics of the stop layers"] = all(
      same(row[2 + 7 * (k - 1) .+ (1:7)], summary7(ls_of[(m, p)]))
      for (row, p) in zip(rows, pairs) for (k, m) in enumerate(methods))
  end
  return r, stops_read
end

"""
Checks of a CAMPS-PP switch file against `want(pair, r)` = (s_switch, s): the header (k column
for `:campspp`), one block per pair, rows `r s_switch s` (`:campssrcpp`) or `r s_switch k s`.
"""
function check_switch(dir, m, pairs, samples, n_gates, want)
  r = Dict{String, Bool}()
  path = joinpath(dir, "$(m)_switch_kim.txt")
  hdr = m == "campssrcpp" ?
    "[run, switch gate (last gate applied in CAMPS; PP starts at the next one; $n_gates = never switched), PP stop gate; one block per pair]" :
    "[run, switch gate (last gate applied in CAMPS; PP starts at the next one; $n_gates = never switched), n. of magic qubits k at the switch, PP stop gate; one block per pair]"
  r["$m switch file header"] = has_header(path, hdr)
  br = block_rows(path)
  ncol = m == "campssrcpp" ? 3 : 4
  r["$m switch file: one block per pair, rows of $ncol"] = [b[1] for b in br] == pairkey.(pairs) &&
    all([Int(row[1]) for row in rows] == 1:samples && all(length(row) == ncol for row in rows) for (_, rows) in br)
  r["$m switch file: one block per pair, rows of $ncol"] || return r
  got = [(p, Int(row[1]), Int(row[2]), Int(row[end])) for ((_, rows), p) in zip(br, pairs) for row in rows]
  bad = [(p, rr, (s1, s2), want(p, rr)) for (p, rr, s1, s2) in got if (s1, s2) != want(p, rr)]
  isempty(bad) || println("  $m switch rows (pair, r, got, want): ", bad)
  r["$m switch file: (s_switch, s) as predicted"] = isempty(bad)
  return r
end

"""
Checks of the PW and PC `_full` files of `:campssrcpp` against `ref(pair)` (a `method_refs`
tuple): one block per pair, one run, the reference's layers (padded as NP: from the last
layer the CAMPS part recorded) and values (relative 1e-12).
"""
function check_pwpc(dir, pairs, ref)
  r = Dict{String, Bool}()
  for k in ("PW", "PC")
    fr = full_runs(joinpath(dir, "resources_kim_$(k)_full_campssrcpp.txt"))
    r["campssrcpp: resources_kim_$(k)_full = reference, padded as NP"] = fr !== nothing &&
      [b[1] for b in fr] == pairkey.(pairs) && all(begin
        got, want = layerdict(rs[1][2], rs[1][3]), ref(p).res[k]
        length(rs) == 1 && sort(collect(keys(got))) == sort(collect(keys(want))) &&
          all(isapprox(got[l], want[l]; atol = 1e-13, rtol = 1e-12) for l in keys(want))
      end for ((_, rs), p) in zip(fr, pairs))
  end
  return r
end

"""
§2: the parameter line (the first header line, `# k1=v1 k2=v2 …`) of every output file in
`dir` has the token `campssrcpp_hardcap=<v>` and not the other value. Returns a named check.
"""
function check_hardcap_param(dir, v::Bool)
  files = isdir(dir) ? filter(f -> endswith(f, ".txt"), readdir(dir)) : String[]
  ok = !isempty(files) && all(begin
      tokens = split(first(eachline(joinpath(dir, f))))
      first(tokens) == "#" && "campssrcpp_hardcap=$v" in tokens && !("campssrcpp_hardcap=$(!v)" in tokens)
    end for f in files)
  ok || println("  campssrcpp_hardcap=$v missing from some parameter line in ", dir)
  return Dict("every parameter line has campssrcpp_hardcap=$v" => ok)
end

"""
§2 DW files (normalised values, hard-cap plan step 6): among `methods`,
`resources_kim_DW[_full|_peak]_<m>.txt` exist for exactly `:camps` and `:campssrcpp`; each has
the layout of the bd file of the same kind (its comment lines are bd's with `bond dim.` →
`discarded weight`, and per pair block the same rows, compared by their first column); the
`_full` values = `want(m, pair)` (layer => w; atol 1e-12, rtol 1e-10).
"""
function check_dw(dir, methods, pairs, want)
  r = Dict{String, Bool}()
  comments(path) = [l for l in readlines(path) if startswith(l, '#')]
  firstcol(path) = [(b, [split(l)[1] for l in lines if !startswith(l, '#')]) for (b, lines) in pair_blocks(path)]
  for m in methods
    has = m in ("camps", "campssrcpp")
    for kind in ("", "_full", "_peak")
      bd = joinpath(dir, "resources_kim_bd$(kind)_$m.txt")
      dw = joinpath(dir, "resources_kim_DW$(kind)_$m.txt")
      r["$m: resources_kim_DW$(kind)_$m.txt $(has ? "exists" : "absent")"] = isfile(dw) == has
      (has && isfile(dw) && isfile(bd)) || continue
      r["$m: DW$(kind) comment lines = bd's with bond dim. → discarded weight"] =
        comments(dw) == replace.(comments(bd), "bond dim." => "discarded weight") &&
        any(occursin("discarded weight", l) for l in comments(dw))
      r["$m: DW$(kind) rows = bd's rows"] = firstcol(dw) == firstcol(bd) && !isempty(firstcol(dw))
    end
    has || continue
    fr = full_runs(joinpath(dir, "resources_kim_DW_full_$m.txt"))
    r["$m: resources_kim_DW_full = reference"] = fr !== nothing && [b[1] for b in fr] == pairkey.(pairs) &&
      all(begin
        got, w = layerdict(rs[1][2], rs[1][3]), want(m, p)
        length(rs) == 1 && sort(collect(keys(got))) == sort(collect(keys(w))) &&
          all(isapprox(got[l], w[l]; atol = 1e-12, rtol = 1e-10) for l in keys(w))
      end for ((_, rs), p) in zip(fr, pairs))
  end
  return r
end

"""
Run the script with `args`, expecting a refusal before any output: a nonzero exit, stderr
matching `pattern` (it names the offending parameter), and `outdir` not created.
"""
function test_refused(outdir, pattern, args...)
  code, out, err = run_script(SCRIPT, args..., "outdir=$outdir")
  ok = code != 0 && occursin(pattern, err) && !ispath(outdir)
  ok || @info "expected a refusal before any output" args code ispath(outdir) err
  @test ok
end

# -- Run settings ---------------------------------------------------------------------------

const KIM_N, KIM_TMAX = 6, 8
const PAIRS = [(0.2, 0.3), (0.0, 0.3), (0.3, 0.0), (0.0, 0.0)]     # (ε_Y, ε_Z); zipped, unsorted
const RANDOM_PAIRS = [(0.3, 0.2), (0.1, 0.2)]                     # same ε_Z
const RANDOM_PP_THL = 1e-4
const CAMPSSRCPP_χ, CAMPSPP_χ = 4, 2
const EXACT = ["mps_thl=1e-15", "pp_thl=1e-14", "campspp_thl=1e-14", "campssrcpp_thl=1e-14"]
const HUGE = ["pp_Pmax=1000000000", "campspp_Pmax=1000000000", "campssrcpp_Pmax=1000000000",
              "camps_χmax=1000000", "mps_χmax=1000000"]
pair_args(ps) = ["εYs=$(join(first.(ps), ','))", "εZs=$(join(last.(ps), ','))"]

# The :string cases at N = 8 (ε_Y = 0, as before the pairs plan)
const STR_N, STR_TMAX = 8, 8
const STR_PAIRS = [(0.0, 0.0), (0.0, 0.3)]
const STR_B = ([:X, :Z, :Y], [5, 3, 2])      # not sorted, distinct letters
const STR_B2 = ([:Y, :X, :Z], [2, 5, 3])     # the (σ_k, s_k) pairs of STR_B in another order
const STR_C = ([:Y], collect(1:STR_N))       # broadcast: the global parity ∏_j Y_j
const PERMS3 = [[1, 2, 3], [1, 3, 2], [2, 1, 3], [2, 3, 1], [3, 1, 2], [3, 2, 1]]

# -- Self-checks of the helpers and dense premises (fast tier, no script needed) -----------

@testset "TestKimScript helpers" begin
  # §2 random draws: one stream of 2N per (sample, pair); u, v different halves
  u, v = spec_uv(1, 0.3, 0.2, 6)
  @test length(u) == length(v) == 6 && all(-1 .<= [u; v] .<= 1)
  @test [u; v] == spec_w(1, 0.3, 0.2, 6) == 2 .* rand(MersenneTwister(hash((101, 0.3, 0.2))), 12) .- 1
  @test u != v && (u, v) != spec_uv(2, 0.3, 0.2, 6) && u != spec_uv(1, 0.1, 0.2, 6)[1]
  @test spec_uv(1, 0, 0.2, 6) == spec_uv(1, 0.0, 0.2, 6)            # Float64 conversion
  @test deviations(:uniform, 1, (0.1, 0.2), 3) == ([0.2, 0.2, 0.2], [0.1, 0.1, 0.1])
  @test deviations(:random, 2, (0.1, 0.2), 3) == (0.2 .* spec_uv(2, 0.1, 0.2, 3)[1], 0.1 .* spec_uv(2, 0.1, 0.2, 3)[2])
  @test pairkey((0, 0.05)) == ("0.0", "0.05")
  # Observables and labels
  @test string_terms(6, [:Z, :Z], [1, 4]) == ["ZIIZII"]
  @test string_terms(8, STR_B...) == ["IYZIXIII"] == string_terms(8, STR_B2...)
  @test string_terms(3, [:Y], 1:3) == ["YYY"]
  @test parity_terms(3) == ["XXX", "YYY", "ZZZ"]
  @test spec_label(STR_B...) == "X5 Z3 Y2" && spec_label(STR_B2...) == "Y2 X5 Z3"
  @test spec_label([:Y], 1:3) == "Y1 Y2 Y3"
  # Stops: first layer with value ≥ B; the cap with s = 0 if none; layer 0 never stops
  vals = Dict(0 => 5, 1 => 2, 2 => 4, 3 => 4, 4 => 9)
  @test predicted_stop(vals, 4, 8) == (2, 1)
  @test predicted_stop(vals, 10, 8) == (8, 0)
  @test predicted_stop(vals, 9, 4) == (4, 1)
  @test summary7([1.0, 2.0, 3.0, 4.0])[[1, 3, 4, 5, 6, 7]] == [2.5, 1.75, 2.5, 3.25, 1.0, 4.0]
  @test isnan(summary7([2.0])[2]) && all(isnan, summary7(Float64[]))
  mktempdir() do dir
    path = joinpath(dir, "f.txt")
    write(path, "# N=6  \n# Cycle x\n\n\n# ε_Y = 0.2, ε_Z = 0.3\n# sample 1\n0\t1.0\n1\t0.5\n\n# sample 2\n0\t-1.0\n1\t0.25\n\n\n# ε_Y = 0.0, ε_Z = 0.3, max sample = 2\n# sample 1\n0\t2.0\n\n\n")
    @test [b[1] for b in pair_blocks(path)] == [("0.2", "0.3"), ("0.0", "0.3")]
    fr = full_runs(path)
    @test fr[1][2] == [(1, [0, 1], [1.0, 0.5]), (2, [0, 1], [-1.0, 0.25])]
    @test fr[2][2] == [(1, [0], [2.0])]
    @test length(label_lines(path)) == 2
    write(path, "# r = run\n# ε = 0.1\n# ε_Y = 0.1, ε_Z = 0.2\n1 4 1\n2 8 0\n\n\n")
    @test length(label_lines(path)) == 2           # `# r = …` is not a label; `# ε = …` is a (wrong) one
    @test !occursin(LABEL_RE, "# ε = 0.1") && !occursin(LABEL_RE, "# ε_Y = 0.1,ε_Z = 0.2")
    @test block_rows(path) == [(("0.1", "0.2"), [[1.0, 4.0, 1.0], [2.0, 8.0, 0.0]])]
  end
end

@testset "check_run and check_switch on a hand-written output directory" begin
  # The spec layouts written by hand for methods = [pp], two pairs, two samples, t_max = 2:
  # pair 1, run 1 stops at layer 1 on its budget, run 2 on the cap; pair 2 both on the cap.
  # Then single faults, each of which must turn some check false.
  ps = [(0.2, 0.3), (0.0, 0.0)]
  traj = Dict((ps[1], 1) => [1.0, 0.5], (ps[1], 2) => [-1.0, 0.25, 0.75],
              (ps[2], 1) => [1.0, 0.0, 1.0], (ps[2], 2) => [1.0, 0.5, 1.0])
  stopd = Dict((ps[1], 1) => (1, 1), (ps[1], 2) => (2, 0), (ps[2], 1) => (2, 0), (ps[2], 2) => (2, 0))
  hdr(h) = "# N=6  \n# Cycle $h\n\n\n"
  lab(p) = "# ε_Y = $(p[1]), ε_Z = $(p[2])\n"
  function write_dir(dir; label = lab, extra = nothing)
    write(joinpath(dir, "runs_kim.txt"), hdr("[run, sample, observable P = Z1 Z4]") * "1 1\n2 2\n")
    write(joinpath(dir, "layers_kim_pp.txt"), hdr("[run, stop layer l, s (1 = budget pp_Pmax reached at l, " *
      "0 = stopped on the cap t_max, 2 = stopped on the wall time run_walltime); one block per pair]") *
      join([label(p) * join(["$r $(stopd[(p, r)][1]) $(stopd[(p, r)][2])\n" for r in 1:2]) * "\n\n" for p in ps]))
    write(joinpath(dir, "evs_kim_pp_14_full.txt"),
      hdr("[layer, ⟨P⟩ (P = Z1 Z4); one block per run (# sample r), one set per pair]") *
      join([label(p) * join(["# sample $r\n" * join(["$(l - 1)\t$v\n" for (l, v) in enumerate(traj[(p, r)])]) * "\n"
                             for r in 1:2]) * "\n" for p in ps]))
    prof = map(ps) do p
      rows = map(0:2) do l
        xs = [traj[(p, r)][l + 1] for r in 1:2 if length(traj[(p, r)]) > l]
        "$l $(mean(xs)) $(length(xs) < 2 ? NaN : std(xs) / sqrt(length(xs)))\n"
      end
      label(p) * join(rows) * "\n\n"
    end
    write(joinpath(dir, "evs_kim_pp_14.txt"), hdr("[layer, mean ⟨P⟩, std. err., over the runs that " *
      "recorded the layer, P = Z1 Z4; one block per pair]") * join(prof))
    write(joinpath(dir, "layers_kim.txt"), hdr("[stop layers]") * join(["$(p[1]) $(p[2]) " *
      join(summary7(Float64[stopd[(p, r)][1] for r in 1:2]), " ") * "\n" for p in ps]))
    write(joinpath(dir, "campssrcpp_switch_kim.txt"), hdr("[run, switch gate (last gate applied in CAMPS; " *
      "PP starts at the next one; 36 = never switched), PP stop gate; one block per pair]") *
      join([label(p) * "1 18 36\n2 36 36\n\n\n" for p in ps]))
    extra === nothing || extra(dir)
  end
  dense(i, p) = [traj[(p, i)]; 9.0]
  chk(dir; kw...) = first(check_run(dir; methods = ["pp"], pairs = ps, samples = 2, obs_hdr = "P = Z1 Z4",
    ev = "⟨P⟩", dense, stops = (m, p, r) -> stopd[(p, r)], tmax = 2, kw...))
  swwant(p, r) = r == 1 ? (18, 36) : (36, 36)
  mktempdir() do dir
    write_dir(dir)
    r = chk(dir)
    @test length(r) >= 15 && all(values(r))
    all(values(r)) || println("unexpected false: ", [k for (k, v) in r if !v])
    @test all(values(check_switch(dir, "campssrcpp", ps, 2, 36, swwant)))
    # Faults
    @test !chk(dir; stops = (m, p, r) -> (2, 0))["pp: stop layers as predicted"]
    @test !chk(dir; dense = (i, p) -> dense(i, p) .+ 1e-6)["pp: per-run values = dense for the run's (sample, pair)"]
    @test !chk(dir; dense = (i, p) -> dense(3 - i, p))["pp: per-run values = dense for the run's (sample, pair)"]
    @test !chk(dir; pairs = reverse(ps))["blocks in pair order"]
    @test !chk(dir; obs_hdr = "P = Z1 Z5")["pp: profile header"]
    @test !check_switch(dir, "campssrcpp", ps, 2, 36, (p, r) -> (36, 36))["campssrcpp switch file: (s_switch, s) as predicted"]
    @test !check_switch(dir, "campspp", ps, 2, 36, swwant)["campspp switch file header"]
  end
  # check_hardcap_param: the token on every first line, the other value absent
  mktempdir() do dir
    write(joinpath(dir, "a.txt"), "# N=6 campssrcpp_hardcap=true t_max=2\n# Cycle x\n")
    write(joinpath(dir, "b.txt"), "# campssrcpp_hardcap=true\n")
    @test only(values(check_hardcap_param(dir, true)))
    @test !only(values(check_hardcap_param(dir, false)))
    write(joinpath(dir, "c.txt"), "# N=6 t_max=2\n# campssrcpp_hardcap=true\n")   # not on the first line
    @test !only(values(check_hardcap_param(dir, true)))
  end
  # check_param_tokens: each k=v on every first line, and no other value of k
  mktempdir() do dir
    write(joinpath(dir, "a.txt"), "# N=6 observable=parities campssrcpp_χ=128 campssrcpp_χmax=3\n# x\n")
    write(joinpath(dir, "b.txt"), "# campssrcpp_χ=128 observable=parities\n")
    @test all(values(check_param_tokens(dir, ["observable=parities", "campssrcpp_χ=128"])))
    @test !any(values(check_param_tokens(dir, ["observable=string", "campssrcpp_χ=16"])))
    write(joinpath(dir, "c.txt"), "# observable=parities campssrcpp_χ=128 campssrcpp_χ=16\n")   # two values
    @test check_param_tokens(dir, ["observable=parities", "campssrcpp_χ=128"]) ==
      Dict("every parameter line has observable=parities" => true, "every parameter line has campssrcpp_χ=128" => false)
    rm(joinpath(dir, "c.txt"))
    write(joinpath(dir, "d.txt"), "# N=6\n# observable=parities campssrcpp_χ=128\n")         # not on the first line
    @test !any(values(check_param_tokens(dir, ["observable=parities", "campssrcpp_χ=128"])))
  end
  # check_dw (step 6): bd and DW files of :camps and :campssrcpp by hand, the layouts of §2
  # (profile, _full, _peak), two pairs, one run; :pp without either. Then single faults.
  let dps = [(0.2, 0.3), (0.0, 0.0)]
    w = Dict((m, p) => Dict(0 => 0.0, 1 => (p == dps[1] ? 0.125 : 1e-16), 2 => (p == dps[1] ? 0.25 : -1e-16))
             for m in ("camps", "campssrcpp"), p in dps)
    want(m, p) = w[(m, p)]
    par = "# methods=camps,campssrcpp,pp N=6  \n"
    files(k, m) = Dict(
      "" => par * "# Cycle [layer, mean $k, std. err., max-run $k, n. of runs; one block per pair]\n\n\n" *
        join(["# ε_Y = $(p[1]), ε_Z = $(p[2]), max sample = 1\n" *
              join(["$l $(k == "bond dim." ? 1 : w[(m, p)][l]) NaN 1 1\n" for l in 0:2]) * "\n\n" for p in dps]),
      "_full" => par * "# Cycle [layer, $k; one block per run (# sample r), one set per pair]\n\n\n" *
        join(["# ε_Y = $(p[1]), ε_Z = $(p[2])\n# sample 1\n" *
              join(["$l\t$(k == "bond dim." ? 1 : w[(m, p)][l])\n" for l in 0:2]) * "\n\n" for p in dps]),
      "_peak" => par * "# Cycle [run, peak $k; one block per pair]\n\n\n" *
        join(["# ε_Y = $(p[1]), ε_Z = $(p[2])\n1 $(k == "bond dim." ? 1 : w[(m, p)][2])\n\n\n" for p in dps]))
    function write_dw(dir)
      for m in ("camps", "campssrcpp"), kind in ("", "_full", "_peak")
        write(joinpath(dir, "resources_kim_bd$(kind)_$m.txt"), files("bond dim.", m)[kind])
        write(joinpath(dir, "resources_kim_DW$(kind)_$m.txt"), files("discarded weight", m)[kind])
      end
    end
    ms = ["camps", "campssrcpp", "pp"]
    mktempdir() do dir
      write_dw(dir)
      r = check_dw(dir, ms, dps, want)
      @test length(r) == 2 * (1 + 3 * 3) + 3 && all(values(r))
      # Faults: a DW file for :pp; a bd-style header left in a DW file; a missing row; a wrong
      # value; the pairs swapped; a DW file missing
      write(joinpath(dir, "resources_kim_DW_full_pp.txt"), "")
      @test !check_dw(dir, ms, dps, want)["pp: resources_kim_DW_full_pp.txt absent"]
    end
    for (fault, key) in [
        (d -> write(joinpath(d, "resources_kim_DW_peak_camps.txt"), files("bond dim.", "camps")["_peak"]),
         "camps: DW_peak comment lines = bd's with bond dim. → discarded weight"),
        (d -> write(joinpath(d, "resources_kim_DW_campssrcpp.txt"),
                    replace(files("discarded weight", "campssrcpp")[""], r"\n2 [^\n]*\n" => "\n")),
         "campssrcpp: DW rows = bd's rows"),
        (d -> write(joinpath(d, "resources_kim_DW_full_camps.txt"),
                    replace(files("discarded weight", "camps")["_full"], "2\t0.25" => "2\t0.2500001")),
         "camps: resources_kim_DW_full = reference"),
        (d -> rm(joinpath(d, "resources_kim_DW_full_campssrcpp.txt")),
         "campssrcpp: resources_kim_DW_full_campssrcpp.txt exists")]
      mktempdir() do dir
        write_dw(dir)
        fault(dir)
        @test !get(check_dw(dir, ms, dps, want), key, true)
      end
    end
    mktempdir() do dir
      write_dw(dir)
      @test !check_dw(dir, ms, reverse(dps), want)["camps: resources_kim_DW_full = reference"]
    end
  end
  for (name, kw, key) in [
      ("a timing file", (extra = d -> write(joinpath(d, "comptime_kim.txt"), ""),), "no timing files (comptime/gctime)"),
      ("a log file", (extra = d -> write(joinpath(d, "kim_N6_pp_log.txt"), ""),), "no log files"),
      ("an ε label", (label = p -> "# ε = $(p[2])\n",), "every label is # ε_Y = <ε_Y>, ε_Z = <ε_Z> (no μ)")]
    mktempdir() do dir
      write_dir(dir; kw...)
      @test !chk(dir)[key]
    end
  end
end

@testset "dense references of the script runs (no script needed)" begin
  N, t = KIM_N, KIM_TMAX
  Z14 = string_terms(N, [:Z, :Z], [1, N ÷ 2 + 1])       # default obs_sites [1, N ÷ 2 + 1]
  @test Z14 == ["ZIIZII"]
  d(p; terms = Z14) = kim_dense_terms(fill(p[2], N), fill(p[1], N), t, N, terms)
  # ε_Y = 0 is the old circuit (the spec circuit without εY) at ε = ε_Z
  @test kim_spec_circuit(0.3, t, N; εY = 0.0) == kim_spec_circuit(0.3, t, N)
  # The pairs see ε_Y and ε_Z, and not swapped: (0.3, 0) ≠ (0, 0.3), (0.2, 0.3) ≠ (0.3, 0.2)
  @test all(maximum(abs, d(p)[2:end]) > 0.05 for p in PAIRS[1:3])
  @test maxabsdiff(d((0.3, 0.0)), d((0.0, 0.3))) > 0.05
  @test maxabsdiff(d((0.2, 0.3)), d((0.3, 0.2))) > 0.05
  @test maxabsdiff(d((0.2, 0.3)), d((0.0, 0.3))) > 0.05          # ε_Y ignored
  # (0, 0) is Clifford: values in {−1, 0, 1}
  @test all(x -> any(isapprox(x, y; atol = 1e-12) for y in (-1, 0, 1)), d((0.0, 0.0)))
  # Parities: t = 0 value (−1)^⌊N/2⌋ (N = 4: +1, N = 6: −1); each term matters at some layer
  # at (0.2, 0.3) (a dropped term or coefficients 1/3 change O)
  @test d((0.2, 0.3); terms = parity_terms(N))[1] ≈ -1
  @test kim_dense_terms(fill(0.3, 4), fill(0.2, 4), 0, 4, parity_terms(4)) ≈ [1.0]
  @test all(maximum(abs, d((0.2, 0.3); terms = [P])) > 0.1 for P in parity_terms(N))
  # Random pairs: the draws matter — v = u, u ↔ v, another sample's draw all change values
  rd(i, p; uv = spec_uv(i, p..., N)) =
    kim_dense_terms(p[2] .* uv[1], p[1] .* uv[2], t, N, Z14)
  for p in RANDOM_PAIRS, i in 1:2
    u, v = spec_uv(i, p..., N)
    @test maximum(abs, rd(i, p)[2:end]) > 0.05
    @test maxabsdiff(rd(i, p), rd(i, p; uv = (u, u))) > 1e-3
    @test maxabsdiff(rd(i, p), rd(i, p; uv = (v, u))) > 1e-3
    @test maxabsdiff(rd(i, p), rd(i, p; uv = spec_uv(3 - i, p..., N))) > 1e-3
  end
  # String cases at N = 8 (ε_Y = 0): every other letter assignment of STR_B differs; reordered
  # pairs are the same string; the broadcast parity ≠ Y on site 1 only
  ds(ps, ss) = kim_dense_terms(fill(0.3, STR_N), zeros(STR_N), STR_TMAX, STR_N, string_terms(STR_N, ps, ss))
  b = ds(STR_B...)
  @test maximum(abs, b[2:end]) > 0.05
  @test all(maxabsdiff(b, ds(STR_B[1][q], STR_B[2])) > 0.05 for q in PERMS3[2:end])
  @test maxabsdiff(b, ds(STR_B[1], sort(STR_B[2]))) > 0.05
  @test maxabsdiff(ds(STR_C...), ds([:Y], [1])) > 0.05 && maximum(abs, ds(STR_C...)[2:end]) > 0.05
end

# -- Script runs (slow tier) ------------------------------------------------------------------

if SLOW
@testset "Dynamics_kim.jl (KIM pairs)" begin
  N, tmax = KIM_N, KIM_TMAX
  L = kim_spec_L(N)
  n_gates = L * tmax
  Z14 = string_terms(N, [:Z, :Z], [1, N ÷ 2 + 1])
  udense = Dict(p => kim_dense_terms(deviations(:uniform, 1, p, N)..., tmax, N, Z14) for p in PAIRS)
  refs = Dict(p => method_refs(deviations(:uniform, 1, p, N)..., Z14; N, tmax,
                               campspp_χ = CAMPSPP_χ, campssrcpp_χ = CAMPSSRCPP_χ) for p in PAIRS)
  active = PAIRS[1:3]                                  # not Clifford
  # Expected CAMPS-PP (s_switch, s) for a run that stopped at layer l: switches happen at the
  # reference's gate unless the run stopped first (cap, budget after the switch, wall time)
  switch_want(ref, l) = (min(ref.switch, L * l), L * l)

  srcpp_refs(hc; χ = CAMPSSRCPP_χ, t = tmax) = Dict(p => method_refs(deviations(:uniform, 1, p, N)..., Z14;
    N, tmax = t, methods = ["campssrcpp"], campspp_χ = CAMPSPP_χ, campssrcpp_χ = χ, srcpp_hardcap = hc)["campssrcpp"]
    for p in PAIRS)
  hc_refs, nohc_refs = srcpp_refs(true), srcpp_refs(false)

  @testset "references and premises (no script needed)" begin
    # Without the hard cap :campssrcpp switches at layer ends only; with it, inside a layer
    # for some active pair (and the switch file shows it)
    @test all(nohc_refs[p].switch == n_gates || nohc_refs[p].switch % L == 0 for p in PAIRS)
    @test any(hc_refs[p].stop == :mid && hc_refs[p].switch % L != 0 for p in active)
    # … where the CAMPS part recorded at least one layer, so the hand-over entry of NP/PW/PC
    # sits at a layer ≥ 1, the layer before the switch layer (§2 padding)
    @test any(hc_refs[p].stop == :mid && L < hc_refs[p].switch &&
              minimum(keys(hc_refs[p].res["NP"])) == fld(hc_refs[p].switch, L) for p in active)
    # The hard cap moves the switch (a script that drops campssrcpp_hardcap, or defaults it
    # to false, fails run 1; run 11 the other way round)
    @test any(hc_refs[p].switch != nohc_refs[p].switch for p in active)
    # Under the hard cap χ = 2 (campspp_χ) and χ = 4 switch at different gates (the χ mix-up
    # shows in run 1); without it they switch at the same layer end (pinned in run 4)
    @test any(srcpp_refs(true; χ = CAMPSPP_χ)[p].switch != hc_refs[p].switch for p in active)
    @test all(srcpp_refs(false; χ = CAMPSPP_χ)[p].switch == nohc_refs[p].switch for p in PAIRS)
    # (0, 0): PP keeps one string; no switch; bond dimension 1
    z = refs[(0.0, 0.0)]
    @test all(==(1), values(z["pp"].stopvals))
    @test z["campssrcpp"].switch == n_gates && z["campspp"].switch == n_gates
    @test hc_refs[(0.0, 0.0)].switch == n_gates
    @test all(==(1), values(z["camps"].stopvals))    # (MPS is entangled by the Clifford gates)
    # :campssrcpp switches mid-run
    @test any(0 < refs[p]["campssrcpp"].switch < n_gates for p in active)
    # Run 4: χ = 16 never switches within 3 layers at (0.2, 0.3), with or without the hard
    # cap (bond dimension ≤ 2^3 = 8 at N = 6), and nor does any larger χ, such as campspp_χ's
    # default (128 since c37284b; §2 doesn't fix it), which run 4 leaves unset
    for hc in (true, false)
      @test srcpp_refs(hc; χ = 16, t = 3)[(0.2, 0.3)].switch == 3L
    end
    # PP grows with ε_Y ≠ 0 and ε_Z = 0 (not Clifford)
    @test maximum(values(refs[(0.3, 0.0)]["pp"].stopvals)) > 1
  end

  mktempdir() do dir
    common = ["N=$N", "t_max=$tmax", "campssrcpp_χ=$CAMPSSRCPP_χ", "campspp_χ=$CAMPSPP_χ", EXACT...]
    out1 = joinpath(dir, "uniform")

    script_group("1. pairs, uniform, budgets not binding") do
      code, so, err = run_script(SCRIPT, common..., "methods=$(join(METHODS_ALL, ','))",
        pair_args(PAIRS)..., HUGE..., "observable=string", "outdir=$out1")
      @test code == 0
      code == 0 || (@info "Dynamics_kim.jl (pairs) failed" so err; return)
      checks, _ = check_run(out1; methods = METHODS_ALL, pairs = PAIRS, samples = 1,
        obs_hdr = "P = Z1 Z4", ev = "⟨P⟩", dense = (i, p) -> udense[p], stops = (m, p, r) -> (tmax, 0), tmax)
      merge!(checks, check_switch(out1, "campssrcpp", PAIRS, 1, n_gates,
        (p, r) -> switch_want(refs[p]["campssrcpp"], tmax)))
      merge!(checks, check_switch(out1, "campspp", PAIRS, 1, n_gates,
        (p, r) -> switch_want(refs[p]["campspp"], tmax)))
      # Resource _full files = the references (bd and NP of :campssrcpp padded: NP from the
      # switch layer on, the hand-over entry 1 there); PP at (0, 0) keeps one string
      for (m, k) in (("campssrcpp", "bd"), ("campssrcpp", "NP"), ("campspp", "NP"), ("pp", "NP"), ("camps", "bd"))
        fr = full_runs(joinpath(out1, "resources_kim_$(k)_full_$m.txt"))
        checks["$m: resources_kim_$(k)_full = reference"] = fr !== nothing &&
          [b[1] for b in fr] == pairkey.(PAIRS) && all(length(rs) == 1 &&
            layerdict(rs[1][2], round.(Int, rs[1][3])) == refs[p][m].res[k] for ((_, rs), p) in zip(fr, PAIRS))
      end
      merge!(checks, check_pwpc(out1, PAIRS, p -> refs[p]["campssrcpp"]))
      merge!(checks, check_hardcap_param(out1, true))
      checks["no eps_kim.txt under :uniform"] = !isfile(joinpath(out1, "eps_kim.txt"))
      # DW files (step 6; exact regime, so w at the rounding drift)
      merge!(checks, check_dw(out1, METHODS_ALL, PAIRS, (m, p) -> refs[p][m].discw))
      test_checks(checks)
    end

    @testset "2. budgets that bind" begin
      vals(m, p) = refs[p][m].stopvals
      # Budget per method: the smallest over the active pairs of the largest value before the
      # cap. (Exact PP counts saturate before t_max, so "reached exactly on the cap" is 2b's.)
      budget = Dict(m => minimum(maximum(v for (l, v) in vals(m, p) if 1 <= l <= tmax - 1)
                                 for p in active if any(1 <= l <= tmax - 1 for l in keys(vals(m, p))))
                    for m in METHODS_ALL)
      want(m, p, rr) = predicted_stop(vals(m, p), budget[m], tmax)
      @testset "premises" begin
        @test all(>=(2), values(budget))
        @test all(any(want(m, p, 1)[1] < tmax && want(m, p, 1)[2] == 1 for p in active) for m in METHODS_ALL)
        @test all(want(m, (0.0, 0.0), 1) == (tmax, 0) for m in ("pp", "campspp", "campssrcpp", "camps"))
        # A value equal to the budget at the stop layer (a `>` rule stops later)
        @test all(any(want(m, p, 1)[2] == 1 && vals(m, p)[want(m, p, 1)[1]] == budget[m] for p in active)
                  for m in METHODS_ALL)
      end
      script_group("2. script run") do
        out2 = joinpath(dir, "binding")
        code, so, err = run_script(SCRIPT, common..., "methods=$(join(METHODS_ALL, ','))",
          pair_args(PAIRS)..., ("$(BUDGET_NAME[m])=$(budget[m])" for m in METHODS_ALL)..., "observable=string",
          "outdir=$out2")
        @test code == 0
        code == 0 || (@info "Dynamics_kim.jl (binding) failed" so err; return)
        checks, _ = check_run(out2; methods = METHODS_ALL, pairs = PAIRS, samples = 1,
          obs_hdr = "P = Z1 Z4", ev = "⟨P⟩", dense = (i, p) -> udense[p], stops = want, tmax)
        merge!(checks, check_switch(out2, "campssrcpp", PAIRS, 1, n_gates,
          (p, r) -> switch_want(refs[p]["campssrcpp"], want("campssrcpp", p, r)[1])))
        for (m, k) in (("campssrcpp", "bd"), ("campssrcpp", "NP"), ("campspp", "NP"), ("pp", "NP"), ("camps", "bd"))
          fr = full_runs(joinpath(out2, "resources_kim_$(k)_full_$m.txt"))
          checks["$m: resources_kim_$(k)_full = reference up to the stop layer"] = fr !== nothing &&
            [b[1] for b in fr] == pairkey.(PAIRS) && all(begin
              l = want(m, p, 1)[1]
              layerdict(rs[1][2], round.(Int, rs[1][3])) == filter(kv -> kv[1] <= l, refs[p][m].res[k])
            end for ((_, rs), p) in zip(fr, PAIRS))
        end
        test_checks(checks)
      end

      # 2b. Budgets reached exactly on a lowered cap tc: the last layer at which each method
      # has an active run with a new largest value (≥ 2); s = 1 at l = tc
      cap_ms = METHODS_ALL
      newmax(v, l) = haskey(v, l) && v[l] >= 2 && all(v[k] < v[l] for k in keys(v) if 1 <= k < l)
      tcs = [l for l in 2:tmax if all(any(newmax(vals(m, p), l) for p in active) for m in cap_ms)]
      @testset "2b. premises" begin
        @test !isempty(tcs)
      end
      if !isempty(tcs)
        tc = maximum(tcs)
        bcap = Dict(m => minimum(vals(m, p)[tc] for p in active if newmax(vals(m, p), tc)) for m in cap_ms)
        wantc(m, p, rr) = predicted_stop(filter(kv -> kv[1] <= tc, vals(m, p)), bcap[m], tc)
        @testset "2b. premises (on the cap)" begin
          @test all(any(wantc(m, p, 1) == (tc, 1) for p in active) for m in cap_ms)
        end
        script_group("2b. budgets reached on the cap") do
          out = joinpath(dir, "on_cap")
          code, so, err = run_script(SCRIPT, "N=$N", "t_max=$tc", "campssrcpp_χ=$CAMPSSRCPP_χ",
            "campspp_χ=$CAMPSPP_χ", EXACT..., "methods=$(join(cap_ms, ','))", pair_args(active)...,
            ("$(BUDGET_NAME[m])=$(bcap[m])" for m in cap_ms)..., "observable=string", "outdir=$out")
          @test code == 0
          code == 0 || (@info "Dynamics_kim.jl (on the cap) failed" so err; return)
          checks, _ = check_run(out; methods = cap_ms, pairs = active, samples = 1, obs_hdr = "P = Z1 Z4",
            ev = "⟨P⟩", dense = (i, p) -> udense[p], stops = wantc, tmax = tc)
          test_checks(checks)
        end
      end

      # 2c. CAMPS and MPS on different χmax, so either method on the other's budget stops
      # elsewhere (a script that hands one method's χmax to the other's driver fails)
      p1 = (0.2, 0.3)
      stop1(m, B) = predicted_stop(vals(m, p1), B, tmax)
      cands(m) = sort(unique([[v for (l, v) in vals(m, p1) if 1 <= l <= tmax && v >= 2]; maximum(values(vals(m, p1))) + 1]))
      χpairs = [(bc, bm) for bc in cands("camps"), bm in cands("mps")
                if bc != bm && stop1("camps", bc) != stop1("camps", bm) && stop1("mps", bm) != stop1("mps", bc)]
      @testset "2c. premises" begin
        @test !isempty(χpairs)
      end
      !isempty(χpairs) && script_group("2c. CAMPS and MPS budgets not swapped") do
        χb = Dict(zip(("camps", "mps"), maximum(χpairs)))
        out = joinpath(dir, "chimax")
        code, so, err = run_script(SCRIPT, "N=$N", "t_max=$tmax", EXACT..., "methods=camps,mps",
          pair_args([p1])..., "camps_χmax=$(χb["camps"])", "mps_χmax=$(χb["mps"])", "observable=string",
          "outdir=$out")
        @test code == 0
        code == 0 || (@info "Dynamics_kim.jl (CAMPS/MPS budgets) failed" so err; return)
        checks, _ = check_run(out; methods = ["camps", "mps"], pairs = [p1], samples = 1, obs_hdr = "P = Z1 Z4",
          ev = "⟨P⟩", dense = (i, p) -> udense[p], stops = (m, p, rr) -> stop1(m, χb[m]), tmax)
        merge!(checks, check_hardcap_param(out, true))     # written also without :campssrcpp
        test_checks(checks)
      end
    end

    @testset "3. random deviations, samples = 2, ragged profile" begin
      samples = 2
      rdense = Dict((i, p) => kim_dense_terms(deviations(:random, i, p, N)..., tmax, N, Z14)
                    for i in 1:samples, p in RANDOM_PAIRS)
      counts = Dict((i, p) => method_refs(deviations(:random, i, p, N)..., Z14; N, tmax, methods = ["pp"],
                      campspp_χ = CAMPSPP_χ, campssrcpp_χ = CAMPSSRCPP_χ, thl_pp = RANDOM_PP_THL)["pp"].stopvals
                    for i in 1:samples, p in RANDOM_PAIRS)
      stop_of(B, p, i) = predicted_stop(counts[(i, p)], B, tmax)
      ragged(B) = count(stop_of(B, p, 1)[1] != stop_of(B, p, 2)[1] for p in RANDOM_PAIRS)
      mixed(B) = any(length(unique(stop_of(B, p, i)[2] for i in 1:samples)) == 2 for p in RANDOM_PAIRS)
      cands = sort(unique(v for c in values(counts) for (l, v) in c if 1 <= l <= tmax && v >= 2))
      B = argmax(b -> (ragged(b), mixed(b), -b), cands)
      @testset "premises" begin
        @test ragged(B) >= 1              # the samples of a pair stop at different layers
      end
      script_group("3. script run") do
        out = joinpath(dir, "random")
        code, so, err = run_script(SCRIPT, "N=$N", "t_max=$tmax", "methods=$(join(METHODS_ALL, ','))",
          "eps_mode=random", "samples=$samples", pair_args(RANDOM_PAIRS)..., "campssrcpp_χ=$CAMPSSRCPP_χ",
          "campspp_χ=$CAMPSPP_χ", "campspp_thl=1e-14", "campssrcpp_thl=1e-14", "mps_thl=1e-15",
          "pp_thl=$RANDOM_PP_THL", "pp_Pmax=$B", "campspp_Pmax=1000000000", "campssrcpp_Pmax=1000000000",
          "camps_χmax=1000000", "mps_χmax=1000000", "observable=string", "outdir=$out")
        @test code == 0
        code == 0 || (@info "Dynamics_kim.jl (random) failed" so err; return)
        checks, _ = check_run(out; methods = METHODS_ALL, pairs = RANDOM_PAIRS, samples, obs_hdr = "P = Z1 Z4",
          ev = "⟨P⟩", dense = (i, p) -> rdense[(i, p)],
          stops = (m, p, rr) -> m == "pp" ? stop_of(B, p, rr) : (tmax, 0),
          dense_methods = ["campssrcpp", "campspp", "camps", "mps"], tmax)
        ef = joinpath(out, "eps_kim.txt")
        checks["eps_kim.txt header"] = has_header(ef,
          "[sample i, u_1 … u_N (ε_Z,j = ε_Z·u_j), v_1 … v_N (ε_Y,j = ε_Y·v_j); one block per pair]")
        eb = block_rows(ef)
        checks["eps_kim.txt: one block per pair, rows i u_1 … u_N v_1 … v_N"] =
          [b[1] for b in eb] == pairkey.(RANDOM_PAIRS) &&
          all(length(rows) == samples && all(length(row) == 2N + 1 for row in rows) &&
              [row[1] for row in rows] == 1:samples for (_, rows) in eb)
        if checks["eps_kim.txt: one block per pair, rows i u_1 … u_N v_1 … v_N"]
          checks["eps_kim.txt: (u, v) = the spec draw of (sample, pair)"] = all(
            row[2:end] == spec_w(Int(row[1]), p..., N) for ((_, rows), p) in zip(eb, RANDOM_PAIRS) for row in rows)
          checks["eps_kim.txt: v ≠ u, and the pairs (same ε_Z) draw differently"] =
            all(maxabsdiff(row[2:N+1], row[N+2:end]) > 0.1 for (_, rows) in eb for row in rows) &&
            all(maxabsdiff(eb[1][2][i], eb[2][2][i]) > 0.1 for i in 1:samples)
        end
        test_checks(checks)
      end
    end

    script_group("4. unselected settings not refused; campssrcpp_χ = 1 switches at once") do
      out = joinpath(dir, "unselected_pp")
      code, so, err = run_script(SCRIPT, "N=$N", "t_max=1", "methods=pp", pair_args([(0.1, 0.2)])...,
        "campssrcpp_thl=0", "campssrcpp_χ=0", "campssrcpp_Pmax=1", "campspp_thl=0", "campspp_Pmax=1",
        "camps_χmax=1", "mps_χmax=1", "campssrcpp_hardcap=false", "outdir=$out")
      ok = code == 0 && isfile(joinpath(out, "layers_kim_pp.txt"))
      ok || @info "Dynamics_kim.jl (unselected settings, pp) failed" so err
      @test ok
      ok && test_checks(check_hardcap_param(out, false))   # written also without :campssrcpp
      ps = [(0.2, 0.3), (0.0, 0.0)]
      # campspp_χ stays at its default (128 since c37284b; any χ ≥ 16 never switches here,
      # premise in "references and premises"): a script that passes it to :campssrcpp fails
      # the switch rows below
      out = joinpath(dir, "chi1")
      code, so, err = run_script(SCRIPT, "N=$N", "t_max=3", "methods=campssrcpp", pair_args(ps)...,
        "campssrcpp_χ=1", "campssrcpp_thl=1e-14", "pp_thl=0", "pp_Pmax=1", "campspp_thl=-1",
        "campspp_Pmax=1", "camps_χmax=1", "mps_χmax=1", "observable=string", "outdir=$out")
      @test code == 0
      code == 0 || (@info "Dynamics_kim.jl (campssrcpp_χ = 1) failed" so err; return)
      d3 = Dict(p => udense[p][1:4] for p in ps)
      checks, _ = check_run(out; methods = ["campssrcpp"], pairs = ps, samples = 1, obs_hdr = "P = Z1 Z4",
        ev = "⟨P⟩", dense = (i, p) -> d3[p], stops = (m, p, r) -> (3, 0), tmax = 3)
      # χ = 1: every bond dimension is ≥ 1, so with the hard cap the switch is after gate 1
      # (KIM gate 1 is not a layer end), also at (0, 0)
      merge!(checks, check_switch(out, "campssrcpp", ps, 1, 3L, (p, r) -> (1, 3L)))
      test_checks(checks)
    end

    @testset "5. refused before any output" begin
      refusals = [
        ("uniform with samples = 2", r"samples", ["eps_mode=uniform", "samples=2"]),
        ("samples = 0 (random)", r"samples", ["eps_mode=random", "samples=0"]),
        ("unknown eps_mode", r"eps_mode", ["eps_mode=gaussian"]),
        ("pp_thl = 0", r"(?<!camps)(?<!campssrc)pp_thl", ["methods=pp", "pp_thl=0"]),
        ("campspp_thl = 0", r"campspp_thl", ["methods=campspp", "campspp_thl=0"]),
        ("campssrcpp_thl = 0", r"campssrcpp_thl", ["methods=campssrcpp", "campssrcpp_thl=0"]),
        ("campssrcpp_thl < 0", r"campssrcpp_thl", ["methods=campssrcpp", "campssrcpp_thl=-1e-10"]),
        ("campssrcpp_χ = 0", r"campssrcpp_χ", ["methods=campssrcpp", "campssrcpp_χ=0"]),
        ("campssrcpp_χ = -1", r"campssrcpp_χ", ["methods=campssrcpp", "campssrcpp_χ=-1"]),
        ("campssrcpp_Pmax = 1", r"campssrcpp_Pmax", ["methods=campssrcpp", "campssrcpp_Pmax=1"]),
        # refused by the parameter parser (§2); before step 3 as an unknown key, which also
        # names it, so this case passes either way
        ("campssrcpp_hardcap not a Bool", r"campssrcpp_hardcap", ["methods=campssrcpp", "campssrcpp_hardcap=maybe"]),
        ("pp_Pmax = 1", r"(?<!camps)(?<!campssrc)pp_Pmax", ["methods=pp", "pp_Pmax=1"]),
        ("campspp_Pmax = 1", r"campspp_Pmax", ["methods=campspp", "campspp_Pmax=1"]),
        ("camps_χmax = 1", r"camps_χmax", ["methods=camps", "camps_χmax=1"]),
        ("mps_χmax = 1", r"mps_χmax", ["methods=mps", "mps_χmax=1"]),
        ("t_max = 0", r"t_max", ["t_max=0"]),
        ("run_walltime = 0", r"run_walltime", ["run_walltime=0"]),
        ("run_walltime = -1", r"run_walltime", ["run_walltime=-1"]),
        ("εYs, εZs of different lengths", r"ε[YZ]s", ["εYs=0,0.1", "εZs=0.1"]),
        ("εYs empty", r"εYs", ["εYs=", "εZs=0.1"]),
        ("εZs empty", r"εZs", ["εYs=0.1", "εZs="]),
        ("both empty", r"ε[YZ]s", ["εYs=", "εZs="]),
        ("repeated pair", r"ε[YZ]s|[Pp]air", ["εYs=0.1,0.2,0.1", "εZs=0.2,0.3,0.2"]),
        ("εs (removed)", r"[Uu]nrecognised[^.]*: εs\.", ["εs=0.1"]),
        ("sites (removed)", r"[Uu]nrecognised[^.]*: sites\.", ["sites=1"]),
        ("unknown method", r"[Mm]ethod", ["methods=campssrcpp,foo"]),
        ("empty methods", r"[Mm]ethod", ["methods="]),
        ("repeated method", r"[Mm]ethod", ["methods=campssrcpp,campssrcpp"]),
        ("observable = z", r"observable", ["observable=z"]),
        ("observable = x", r"observable", ["observable=x"]),
        # validated only under :string (§2), which is not the default since 2026-12-07
        ("obs_sites empty", r"obs_sites", ["observable=string", "obs_sites="]),
        ("obs_sites repeated", r"obs_sites", ["observable=string", "obs_sites=2,2"]),
        ("obs_sites 0", r"obs_sites", ["observable=string", "obs_sites=0,2"]),
        ("obs_sites N + 1", r"obs_sites", ["observable=string", "obs_sites=1,$(N + 1)"]),
        ("obs_paulis with I", r"obs_paulis", ["observable=string", "obs_paulis=I,Z"]),
        ("obs_paulis lower case", r"obs_paulis", ["observable=string", "obs_paulis=z,z"]),
        ("obs_paulis of length 3, two sites", r"obs_paulis", ["observable=string", "obs_paulis=Z,Z,Z"]),
        ("N = 1, default obs_sites [1, 1] under :string", r"obs_sites", ["N=1", "observable=string"])]
      # Each case is checked only against the new script (the old one refuses εYs itself)
      script_group("5. refusals") do
        for (k, (name, pattern, args)) in enumerate(refusals)
          @testset "$name" begin
            Nargs = any(startswith("N="), args) ? String[] : ["N=$N"]
            # A neutral directory name, so a script that echoes its outdir can't match
            test_refused(joinpath(dir, "refused_$k"), pattern, Nargs..., "t_max=2", args...)
          end
        end
      end
    end

    @testset "6. wall time" begin
      ps = [(0.2, 0.3), (0.0, 0.0)]
      @testset "premises" begin
        @test refs[(0.2, 0.3)]["pp"].stopvals[1] >= 2      # PP's budget 2 binds at layer 1 …
        @test refs[(0.0, 0.0)]["pp"].stopvals[1] == 1      # … but not at (0, 0)
      end
      for t in (3, 1)
        script_group("6. run_walltime = 1e-9, t_max = $t") do
          out = joinpath(dir, "walltime_$t")
          code, so, err = run_script(SCRIPT, "N=$N", "t_max=$t", "campssrcpp_χ=$CAMPSSRCPP_χ",
            "campspp_χ=$CAMPSPP_χ", EXACT..., "methods=$(join(METHODS_ALL, ','))", pair_args(ps)...,
            HUGE[2:end]..., "pp_Pmax=2", "run_walltime=1e-9", "observable=string", "outdir=$out")
          @test code == 0
          code == 0 || (@info "Dynamics_kim.jl (wall time) failed" so err; return)
          # Layer 1: s = 1 where the budget binds there, else 0 on the cap (t_max = 1), else 2
          stop(m, p, r) = (m == "pp" && refs[p]["pp"].stopvals[1] >= 2) ? (1, 1) : (1, t == 1 ? 0 : 2)
          checks, _ = check_run(out; methods = METHODS_ALL, pairs = ps, samples = 1, obs_hdr = "P = Z1 Z4",
            ev = "⟨P⟩", dense = (i, p) -> udense[p][1:t+1], stops = stop, tmax = t)
          # PP not started after the CAMPS part's wall-time stop at layer 1 (s_switch = s = L),
          # unless it switched inside layer 1 (then PP starts and stops at L)
          merge!(checks, check_switch(out, "campssrcpp", ps, 1, L * t, (p, r) -> switch_want(refs[p]["campssrcpp"], 1)))
          merge!(checks, check_switch(out, "campspp", ps, 1, L * t, (p, r) -> switch_want(refs[p]["campspp"], 1)))
          test_checks(checks)
        end
      end
    end

    @testset "7. observable = :parities" begin
      ps = [(0.2, 0.3), (0.0, 0.0)]
      pdense = Dict(p => kim_dense_terms(deviations(:uniform, 1, p, N)..., tmax, N, parity_terms(N)) for p in ps)
      outp = joinpath(dir, "parities")
      script_group("7. parities vs dense, N = 6") do
        code, so, err = run_script(SCRIPT, common..., "methods=$(join(METHODS_ALL, ','))", pair_args(ps)...,
          HUGE..., "observable=parities", "outdir=$outp")
        @test code == 0
        code == 0 || (@info "Dynamics_kim.jl (parities) failed" so err; return)
        checks, _ = check_run(outp; methods = METHODS_ALL, pairs = ps, samples = 1, obs_hdr = PARITY_HDR,
          ev = "⟨O⟩", dense = (i, p) -> pdense[p], stops = (m, p, r) -> (tmax, 0), tmax)
        fr = full_runs(onefile(outp, r"^evs_kim_pp_[^_]+_full\.txt$"))
        checks["t = 0 value (−1)^⌊N/2⌋ = −1"] = fr !== nothing && all(rs[1][3][1] ≈ -1 for (_, rs) in fr)
        np = full_runs(joinpath(outp, "resources_kim_NP_full_pp.txt"))
        checks["PP starts from 3 strings; ≤ 3 at (0, 0)"] = np !== nothing && length(np) == 2 &&
          all(rs[1][3][1] == 3 for (_, rs) in np) && all(≤(3), np[2][2][1][3])
        # Neither CAMPS-PP switches at (0, 0)
        sw = [block_rows(joinpath(outp, "$(m)_switch_kim.txt")) for m in ("campssrcpp", "campspp")]
        checks["no CAMPS-PP switch at (0, 0)"] = all(length(b) == 2 && b[2][2][1][2] == n_gates for b in sw)
        test_checks(checks)
      end
      script_group("7. linearity: O = X-parity + Y-parity + Z-parity runs") do
        ms = ["pp", "campssrcpp"]
        fp = Dict(m => full_runs(onefile(outp, Regex("^evs_kim_$(m)_[^_]+_full\\.txt\$"))) for m in ms)
        @test all(!isnothing, values(fp))
        any(isnothing, values(fp)) && return
        parts = Dict{Tuple{String, Symbol}, Any}()
        for σ in (:X, :Y, :Z)
          out = joinpath(dir, "parity_$σ")
          code, so, err = run_script(SCRIPT, common..., "methods=$(join(ms, ','))", pair_args(ps)..., HUGE...,
            "observable=string", "obs_paulis=$σ", "obs_sites=$(join(1:N, ','))", "outdir=$out")
          @test code == 0
          code == 0 || (@info "Dynamics_kim.jl (parity part $σ) failed" so err; return)
          for m in ms
            parts[(m, σ)] = full_runs(onefile(out, Regex("^evs_kim_$(m)_[^_]+_full\\.txt\$")))
          end
        end
        vals_of(fr) = [rs[1][3] for (_, rs) in fr]
        for m in ms
          o = vals_of(fp[m])
          sumof(σs) = [sum(vals_of(parts[(m, σ)])[k] for σ in σs) for k in eachindex(o)]
          @test all(maxabsdiff(a, b) <= 1e-10 for (a, b) in zip(sumof((:X, :Y, :Z)), o))
          # Negative: any two of the three terms are not O
          for σs in ((:X, :Y), (:X, :Z), (:Y, :Z))
            @test any(maxabsdiff(a, b) > 1e-3 for (a, b) in zip(sumof(σs), o))
          end
        end
      end
      script_group("7. N = 4: t = 0 value +1, default outdirs, obs_sites=1,1 accepted") do
        wd = mktempdir(dir)
        code, so, err = run_script(SCRIPT, "N=4", "t_max=2", "methods=pp", "pp_thl=1e-14",
          pair_args([(0.2, 0.3)])..., "observable=parities", "obs_sites=1,1"; dir = wd)
        ok = code == 0 && isdir(joinpath(wd, "output", "Dynamics_kim_parities")) &&
          !ispath(joinpath(wd, "output", "Dynamics_kim"))
        ok || @info "parities, default outdir" code readdir(wd) so err
        @test ok
        if ok
          o = joinpath(wd, "output", "Dynamics_kim_parities")
          fr = full_runs(onefile(o, r"^evs_kim_pp_[^_]+_full\.txt$"))
          want = kim_dense_terms(fill(0.3, 4), fill(0.2, 4), 2, 4, parity_terms(4))
          @test want[1] ≈ 1.0
          @test fr !== nothing && length(fr) == 1 && maxabsdiff(fr[1][2][1][3], want) <= 1e-10
        end
        wd = mktempdir(dir)
        code, so, err = run_script(SCRIPT, "N=4", "t_max=1", "methods=pp", pair_args([(0.1, 0.2)])...,
          "observable=string"; dir = wd)
        ok = code == 0 && isfile(joinpath(wd, "output", "Dynamics_kim", "runs_kim.txt")) &&
          !ispath(joinpath(wd, "output", "Dynamics_kim_parities")) && !ispath(joinpath(wd, "output", "Dynamics_kim_string"))
        ok || @info ":string, default outdir" code readdir(wd) so err
        @test ok
      end
      # No observable and no outdir (§2, 2026-12-07): the default :parities, written to
      # output/Dynamics_kim_parities only; the parameter line has the defaults §2 states
      # (spelling as the parameter line writes values: Symbol without ':', Float64 as `string`)
      script_group("7. default observable :parities, its outdir, stated defaults") do
        wd = mktempdir(dir)
        code, so, err = run_script(SCRIPT, "N=4", "t_max=1", "methods=pp", "pp_thl=1e-14",
          pair_args([(0.1, 0.2)])...; dir = wd)
        o = joinpath(wd, "output", "Dynamics_kim_parities")
        ok = code == 0 && isfile(joinpath(o, "runs_kim.txt")) && readdir(joinpath(wd, "output")) == ["Dynamics_kim_parities"]
        ok || @info "default observable, default outdir" code readdir(wd) so err
        @test ok
        ok || return
        checks = check_param_tokens(o, ["observable=parities", "campssrcpp_χ=128", "campssrcpp_thl=1.0e-8",
                                        "campssrcpp_Pmax=100000000", "campssrcpp_hardcap=true"])
        checks["runs_kim.txt header names O"] = has_header(joinpath(o, "runs_kim.txt"),
          "[run, sample, observable $PARITY_HDR]")
        fr = full_runs(onefile(o, r"^evs_kim_pp_[^_]+_full\.txt$"))
        want = kim_dense_terms(fill(0.2, 4), fill(0.1, 4), 1, 4, parity_terms(4))
        # Premise: the old default observable Z1 Z3 gives other values here
        @test maxabsdiff(want, kim_dense_terms(fill(0.2, 4), fill(0.1, 4), 1, 4, string_terms(4, [:Z, :Z], [1, 3]))) > 1e-3
        checks["values = dense of X^⊗4 + Y^⊗4 + Z^⊗4"] = fr !== nothing && length(fr) == 1 &&
          maxabsdiff(fr[1][2][1][3], want) <= 1e-10
        test_checks(checks)
      end
    end

    @testset "8. :string cases, N = 8" begin
      Ns, ts = STR_N, STR_TMAX
      outs = Dict{String, String}()
      for (k, (name, (σs, ss))) in enumerate([("X5 Z3 Y2", STR_B), ("reordered pairs Y2 X5 Z3", STR_B2),
                                               ("broadcast Y parity", STR_C)])
        script_group("8. $name") do
          out = joinpath(dir, "string_$k")
          outs[name] = out
          code, so, err = run_script(SCRIPT, "N=$Ns", "t_max=$ts", "campssrcpp_χ=$CAMPSSRCPP_χ",
            "campspp_χ=4", EXACT..., HUGE..., "methods=$(join(METHODS_ALL, ','))", pair_args(STR_PAIRS)...,
            "observable=string", "obs_paulis=$(join(σs, ','))", "obs_sites=$(join(ss, ','))", "outdir=$out")
          @test code == 0
          code == 0 || (@info "Dynamics_kim.jl ($name) failed" so err; return)
          dd = Dict(p => kim_dense_terms(deviations(:uniform, 1, p, Ns)..., ts, Ns, string_terms(Ns, σs, ss))
                    for p in STR_PAIRS)
          checks, _ = check_run(out; methods = METHODS_ALL, pairs = STR_PAIRS, samples = 1,
            obs_hdr = "P = $(spec_label(σs, ss))", ev = "⟨P⟩", dense = (i, p) -> dd[p],
            stops = (m, p, r) -> (ts, 0), tmax = ts)
          if startswith(name, "reordered") && haskey(outs, "X5 Z3 Y2")
            checks["same values as X5 Z3 Y2, run by run"] = all(begin
                r1 = full_runs(onefile(outs["X5 Z3 Y2"], Regex("^evs_kim_$(m)_[^_]+_full\\.txt\$")))
                r2 = full_runs(onefile(out, Regex("^evs_kim_$(m)_[^_]+_full\\.txt\$")))
                r1 !== nothing && r2 !== nothing && length(r1) == length(r2) &&
                  all(maxabsdiff(b1[2][1][3], b2[2][1][3]) <= 1e-12 for (b1, b2) in zip(r1, r2))
              end for m in METHODS_ALL)
          end
          test_checks(checks)
        end
      end
    end

    script_group("9. parallel runs: byte-identical outputs at -t 1, 2, 4") do
      # Pair 1 is slow, pair 2 = (0, 0) fast; methods run in order campssrcpp … pp with
      # binding budgets, so with several threads runs finish out of run order. A script that
      # writes results in completion order differs. Not caught (step 4 mutant S_PAIR_WRITE):
      # a script that writes a pair before all its runs finished. The main task, which
      # writes, runs on thread 1 and gets it back only after a run there ends, by which time
      # the runs it would race with have finished (also with a fast pair before slow ones,
      # more runs than threads, N = 8).
      args = ["N=$N", "t_max=6", "methods=$(join(METHODS_ALL, ','))", "eps_mode=random", "samples=3",
              pair_args([(0.3, 0.3), (0.0, 0.0)])..., "campssrcpp_χ=4", "campspp_χ=4", "pp_Pmax=200",
              "campspp_Pmax=200", "campssrcpp_Pmax=200", "camps_χmax=8", "mps_χmax=8"]
      texts = Dict{Int, Dict{String, String}}()
      for n in (1, 2, 4)
        out = joinpath(dir, "threads_$n")
        code, so, err = run_script(SCRIPT, args..., "outdir=$out"; threads = n)
        @test code == 0
        code == 0 || (@info "Dynamics_kim.jl at -t $n failed" so err; return)
        texts[n] = Dict(f => read(joinpath(out, f), String) for f in readdir(out))
      end
      files = sort(collect(keys(texts[1])))
      @test !isempty(files)
      @test !any(f -> occursin(r"comptime|gctime|_log\.txt$", f), files)
      for n in (2, 4)
        @test sort(collect(keys(texts[n]))) == files
        diff = [f for f in files if get(texts[n], f, nothing) != texts[1][f]]
        isempty(diff) || @info "files that differ at -t $n from -t 1" diff
        @test isempty(diff)
      end
      # No warm-up draw: the samples of eps_kim.txt are numbered from 1
      eb = block_rows(joinpath(dir, "threads_1", "eps_kim.txt"))
      @test length(eb) == 2 && all([row[1] for row in rows] == 1:3 for (_, rows) in eb)
    end

    # 10. The CAMPS-part settings of :campssrcpp (§2 "Methods") reach campssrc. The expected
    # values come from the same drivers with these settings (truncating, so not dense); the
    # check named "per-run values = dense" compares with them here.
    @testset "10. campssrcpp_camps_thl, _crit, _strat" begin
      ps10, t10, χ10 = [(0.0, 0.3), (0.2, 0.3)], 6, 8
      set10 = (srcpp_camps_thl = 1e-2, srcpp_crit = :entangle, srcpp_strat = :brickwork)
      ref10(; kw...) = Dict(p => method_refs(deviations(:uniform, 1, p, N)..., Z14; N, tmax = t10,
        methods = ["campssrcpp"], campspp_χ = CAMPSPP_χ, campssrcpp_χ = χ10, set10..., kw...)["campssrcpp"]
        for p in ps10)
      want = ref10()
      differs(a, b) = a.switch != b.switch || a.res != b.res || maxabsdiff(a.evs, b.evs) > 1e-6
      @testset "premises" begin
        # A script that passes the :camps setting (here its default) for any one of the three
        for kw in ((srcpp_camps_thl = 1e-12,), (srcpp_crit = :chi3,), (srcpp_strat = :snake,),
                   (srcpp_camps_thl = 1e-12, srcpp_crit = :chi3, srcpp_strat = :snake))
          other = ref10(; kw...)
          @test any(differs(want[p], other[p]) for p in ps10)
        end
        @test all(L <= want[p].switch < L * t10 for p in ps10)   # switches mid-run: PP part runs
        @test any(want[p].flagged >= 1 for p in ps10)   # the flag meets the hard cap
        @test all(length(want[p].evs) == t10 + 1 for p in ps10)
      end
      script_group("10. script run") do
        out = joinpath(dir, "srcpp_settings")
        code, so, err = run_script(SCRIPT, "N=$N", "t_max=$t10", "methods=campssrcpp", pair_args(ps10)...,
          "campssrcpp_χ=$χ10", "campssrcpp_thl=1e-14", "campssrcpp_Pmax=1000000000",
          "campssrcpp_camps_thl=1e-2", "campssrcpp_crit=entangle", "campssrcpp_strat=brickwork",
          "observable=string", "outdir=$out")
        @test code == 0
        code == 0 || (@info "Dynamics_kim.jl (campssrcpp settings) failed" so err; return)
        checks, _ = check_run(out; methods = ["campssrcpp"], pairs = ps10, samples = 1, obs_hdr = "P = Z1 Z4",
          ev = "⟨P⟩", dense = (i, p) -> want[p].evs, stops = (m, p, r) -> (t10, 0), tmax = t10)
        merge!(checks, check_switch(out, "campssrcpp", ps10, 1, L * t10,
          (p, r) -> switch_want(want[p], t10)))
        for k in ("bd", "NP")
          fr = full_runs(joinpath(out, "resources_kim_$(k)_full_campssrcpp.txt"))
          checks["campssrcpp: resources_kim_$(k)_full = reference"] = fr !== nothing &&
            [b[1] for b in fr] == pairkey.(ps10) && all(length(rs) == 1 &&
              layerdict(rs[1][2], round.(Int, rs[1][3])) == want[p].res[k] for ((_, rs), p) in zip(fr, ps10))
        end
        test_checks(checks)
      end
    end

    # 11. campssrcpp_hardcap = false (§2: the default is true): the run-1 settings with
    # :campssrcpp only. Premises in "references and premises": without the hard cap the
    # switches are at layer ends, and they differ from the default's for some pair.
    @testset "11. campssrcpp_hardcap = false: switches at layer ends" begin
      script_group("11. script run") do
        out = joinpath(dir, "no_hardcap")
        code, so, err = run_script(SCRIPT, common..., "methods=campssrcpp", pair_args(PAIRS)..., HUGE...,
          "campssrcpp_hardcap=false", "observable=string", "outdir=$out")
        @test code == 0
        code == 0 || (@info "Dynamics_kim.jl (campssrcpp_hardcap = false) failed" so err; return)
        checks, _ = check_run(out; methods = ["campssrcpp"], pairs = PAIRS, samples = 1, obs_hdr = "P = Z1 Z4",
          ev = "⟨P⟩", dense = (i, p) -> udense[p], stops = (m, p, r) -> (tmax, 0), tmax)
        merge!(checks, check_switch(out, "campssrcpp", PAIRS, 1, n_gates, (p, r) -> switch_want(nohc_refs[p], tmax)))
        for k in ("bd", "NP")
          fr = full_runs(joinpath(out, "resources_kim_$(k)_full_campssrcpp.txt"))
          checks["campssrcpp: resources_kim_$(k)_full = reference without the hard cap"] = fr !== nothing &&
            [b[1] for b in fr] == pairkey.(PAIRS) && all(length(rs) == 1 &&
              layerdict(rs[1][2], round.(Int, rs[1][3])) == nohc_refs[p].res[k] for ((_, rs), p) in zip(fr, PAIRS))
        end
        merge!(checks, check_pwpc(out, PAIRS, p -> nohc_refs[p]))
        merge!(checks, check_hardcap_param(out, false))
        test_checks(checks)
      end
    end

    # 12. Normalised values (§2 "Normalised values", hard-cap plan step 6): `:camps` and
    # `:campssrcpp` at camps_thl = campssrcpp_camps_thl = 1e-2 (truncating; the run-10 pairs,
    # t_max = 6, campssrcpp_χ = 8, other CAMPS settings at their defaults). Values = the
    # normalised references (`method_refs`: the CAMPS part divided by ⟨ψ|ψ⟩, PP by
    # ⟨ψ_switch|ψ_switch⟩), DW files as `check_dw` with the references' w. The parameter line
    # has no `normalized` token (the script has no such parameter).
    @testset "12. truncating CAMPS thresholds: normalised values, DW files" begin
      ps12, t12, χ12 = [(0.0, 0.3), (0.2, 0.3)], 6, 8
      ref12(; kw...) = Dict(p => method_refs(deviations(:uniform, 1, p, N)..., Z14; N, tmax = t12,
        methods = ["camps", "campssrcpp"], campspp_χ = CAMPSPP_χ, campssrcpp_χ = χ12, camps_thl = 1e-2,
        srcpp_camps_thl = 1e-2, kw...) for p in ps12)
      want = ref12()
      @testset "premises" begin
        # Normalising shows in both methods, w is visibly > 0, and :campssrcpp hands over to PP
        unnorm, norm12 = ref12(; normalized = false), ref12(; normalized = true)
        for m in ("camps", "campssrcpp")
          @test any(maxabsdiff(norm12[p][m].evs, unnorm[p][m].evs) > 1e-3 for p in ps12)
          @test any(maximum(values(norm12[p][m].discw)) > 1e-3 for p in ps12)
          @test all(length(want[p][m].evs) == t12 + 1 for p in ps12)
        end
        @test any(L <= want[p]["campssrcpp"].switch < L * t12 for p in ps12)
        # PP's values, divided by ⟨ψ_switch|ψ_switch⟩, differ from undivided ones (a script
        # whose PP part is not normalised fails)
        @test any(begin
            nc = length(norm12[p]["campssrcpp"].res["bd"])
            maxabsdiff(norm12[p]["campssrcpp"].evs[nc+1:end], unnorm[p]["campssrcpp"].evs[nc+1:end]) > 1e-3
          end for p in ps12)
      end
      script_group("12. script run") do
        out = joinpath(dir, "truncating")
        code, so, err = run_script(SCRIPT, "N=$N", "t_max=$t12", "methods=camps,campssrcpp", pair_args(ps12)...,
          "campssrcpp_χ=$χ12", "campssrcpp_thl=1e-14", HUGE..., "camps_thl=1e-2", "campssrcpp_camps_thl=1e-2",
          "observable=string", "outdir=$out")
        @test code == 0
        code == 0 || (@info "Dynamics_kim.jl (truncating CAMPS thresholds) failed" so err; return)
        ms = ["camps", "campssrcpp"]
        checks, _ = check_run(out; methods = ms, pairs = ps12, samples = 1, obs_hdr = "P = Z1 Z4",
          ev = "⟨P⟩", dense = (i, p) -> nothing, dense_methods = String[], stops = (m, p, r) -> (t12, 0),
          tmax = t12)
        for m in ms
          fr = full_runs(onefile(out, Regex("^evs_kim_$(m)_[^_]+_full\\.txt\$")))
          checks["$m: per-run values = the normalised reference"] = fr !== nothing &&
            [b[1] for b in fr] == pairkey.(ps12) && all(length(rs) == 1 && rs[1][2] == 0:t12 &&
              maxabsdiff(rs[1][3], want[p][m].evs) <= 1e-10 for ((_, rs), p) in zip(fr, ps12))
          fb = full_runs(joinpath(out, "resources_kim_bd_full_$m.txt"))
          checks["$m: resources_kim_bd_full = reference"] = fb !== nothing &&
            [b[1] for b in fb] == pairkey.(ps12) && all(length(rs) == 1 &&
              layerdict(rs[1][2], round.(Int, rs[1][3])) == want[p][m].res["bd"] for ((_, rs), p) in zip(fb, ps12))
        end
        merge!(checks, check_switch(out, "campssrcpp", ps12, 1, L * t12, (p, r) -> switch_want(want[p]["campssrcpp"], t12)))
        checks["no `normalized` token in any parameter line"] = all(
          !any(startswith(tok, "normalized") for tok in split(first(eachline(joinpath(out, f)))))
          for f in readdir(out) if endswith(f, ".txt"))
        merge!(checks, check_dw(out, ms, ps12, (m, p) -> want[p][m].discw))
        test_checks(checks)
      end
    end
  end
end
end
