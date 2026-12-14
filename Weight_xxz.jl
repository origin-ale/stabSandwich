using CampsPP
using CampsPP: label_header
using ITensors, ITensorMPS

import PauliPropagation as pp

using Statistics
using Random: MersenneTwister

@isdefined(ScriptSetup) || include(joinpath(@__DIR__, "scripts", "ScriptSetup.jl"))
using .ScriptSetup

# PP weight truncation in doped Floquet XXZ circuits (transferred magnetization, domain-wall
# initial states; circuits, draws and observable as in Comptime_prob_tm.jl). For each doping
# count n, sample i and method, one run per cap w in max_weights, whose PP part drops every
# Pauli string with more than w non-identity sites (w = N: no cap; not run unless given). Runs
# go one after another, the highest cap first (after an untimed warm-up per method), and are
# timed. The error of a run is err(l) = ⟨O⟩(l) − ⟨O⟩_ref(l) on the layers both recorded, with
# ⟨O⟩_ref either the same method's run at the highest cap in max_weights (reference =
# :maxweight, a convergence check: an estimate of the error only, NaN for that run itself) or
# an exact dense statevector on the same gates (reference = :dense, N ≤ 24).
# E.g.
#   julia --project=. Weight_xxz.jl magic_counts=10,20 samples=5 max_weights=4,6,8,46
#   julia --project=. Weight_xxz.jl N=16 reference=dense methods=campspp,pp campspp_χ=16

# == Parameters ===============================================================
params = @parameters begin
  # Methods, all with a PP part: :campspp (CAMPS-PP), :campssrcpp (CAMPS-PP with the search
  # disentangler), :pp (PP alone)
  methods = [:campspp]

  N = 46
  t = N ÷ 2 # Layers (cycles)
  magic_mode = :xy # Dope on XX-YY with 3π/16 or on ZZ with π/3
  μ = 0.6
  ϕ = π/4
  θ = π/4

  # Doping counts, one block each (exactly n doped triples per sample, as
  # Comptime_prob_tm.jl; at N = 46, n = 10, 20, 40 are about the old p = 0.01, 0.02, 0.04)
  magic_counts = [10, 20, 40, 75]
  samples = 5
  # Sample i draws its initial state from seed rng_seed + i and its mask from
  # hash((rng_seed + i, n)): the same samples as Comptime_prob_tm.jl with the same rng_seed
  rng_seed = 100

  # PP weight caps, each in 0:N (N = no cap, run only if given here)
  max_weights = [4, 6, 8]
  # Reference of the error: :maxweight (the same method at the highest cap in max_weights; a
  # convergence estimate) or :dense (exact statevector, N ≤ 24)
  reference = :maxweight

  # Wall time per run (s); Inf = no limit. Checked at layer ends only
  run_walltime = Inf

  # CAMPS-PP (sandwich), as in Comptime_prob_tm.jl
  campspp_χ = 64
  campspp_thl = 1e-10
  campspp_Pmax = 1_000_000_000

  # CAMPS-PP with the search disentangler
  campssrcpp_χ = 64
  campssrcpp_camps_thl = 1e-12
  campssrcpp_crit = :chi3
  campssrcpp_strat = :snake
  campssrcpp_thl = 1e-10
  campssrcpp_Pmax = 1_000_000_000
  campssrcpp_hardcap = true

  # Pauli propagation
  pp_thl = 1e-10
  pp_Pmax = 1_000_000_000

  blas_threads = 1

  outdir = "output/Weight_xxz"
end

# == Validation ===============================================================

let unknown = setdiff(methods, [:campspp, :campssrcpp, :pp])
  isempty(unknown) || error("Unrecognised method(s): $unknown")
end
isempty(methods) && error("No methods selected to run")
allunique(methods) || error("Repeated method(s) in $methods")
isempty(max_weights) && error("No max_weights given")
all(w -> w isa Integer && 0 <= w <= N, max_weights) ||
  error("max_weights must be integers in 0:$N ($N = no cap), got $max_weights")
allunique(max_weights) || error("Repeated weight cap(s) in $max_weights")
reference == :maxweight && length(max_weights) < 2 &&
  error("reference = :maxweight compares with the highest cap: needs ≥ 2 max_weights, got $max_weights")
isempty(magic_counts) && error("No doping counts given")
let ntriples = length(last(xxz_circuit(ϕ, θ, 1, N))) ÷ 3 * t
  all(n -> n isa Integer && 0 <= n <= ntriples, magic_counts) ||
    error("Doping counts must be integers in 0:$ntriples, got $magic_counts")
end
samples >= 1 || error("Need at least 1 sample, got $samples")
t >= 1 || error("t must be ≥ 1, got $t")
reference in (:maxweight, :dense) ||
  error("reference must be :maxweight or :dense, got :$reference")
reference == :dense && N > 24 &&
  error("reference = :dense needs 2^N amplitudes: N ≤ 24, got N = $N (use reference = maxweight)")
magic_mode in (:xy, :z) || error("Unrecognised magic_mode: $magic_mode")
magic_phase, magic_doping = magic_mode == :xy ? (3π/16, xy_magic) : (π/3, z_magic)

setup_threads(blas_threads)
param_info = param_header(params; exclude = (:outdir,))

# Caps in run order: the highest first (the :maxweight reference). Passed to PP as Float64,
# as in the warm-up, so that every run uses the same compiled code
caps = sort(Float64.(max_weights); rev = true)
caplabel(w) = string(Int(w))

# == Circuits and draws (as Comptime_prob_tm.jl) ==============================

gates_ref, phases_ref = xxz_circuit(ϕ, θ, t, N)
layer_ends = layerends(N, t, xxz_circuit)
n_gates = length(gates_ref)

sample_onebitinds(i) = domainwallstate(MersenneTwister(rng_seed + i), N, μ)[2]
sample_mask(i, n) = doping_mask_count(MersenneTwister(hash((rng_seed + i, n))), phases_ref, n)
doped_phases(mask) = magic_doping(phases_ref, mask; magicphase = magic_phase)

# == Dense reference ==========================================================
# Basis index b = Σ_j b_j 2^(j−1) (qubit 1 = least significant bit) at ψ[b + 1]. A Pauli
# string with flip mask x, sign mask z and ny Y's acts as P|b⟩ = i^ny (−1)^popcount(b & z)
# |b ⊻ x⟩ (Y = iXZ); the gate exp(iϕP) is cos ϕ + i sin ϕ P. Same gates as the methods.

ipow(k) = (1.0 + 0im, 0.0 + 1im, -1.0 + 0im, 0.0 - 1im)[mod(k, 4) + 1]

"(x, z, ny) of a Pauli string given as symbols on qubits."
function pauli_masks(symbols, qinds)
  x = 0; z = 0; ny = 0
  for (σ, q) in zip(symbols, qinds)
    bit = 1 << (q - 1)
    σ in (:X, :Y) && (x |= bit)
    σ in (:Y, :Z) && (z |= bit)
    σ == :Y && (ny += 1)
  end
  return x, z, ny
end

term_masks(term, N) = pauli_masks(
  [(:I, :X, :Y, :Z)[Int(pp.getpauli(term, j)) + 1] for j in 1:N], 1:N)

"ψ ← exp(iϕP) ψ, with `tmp` a buffer of the same length."
function apply_rot!(ψ, tmp, (x, z, ny), ϕ)
  c, s = cos(ϕ), sin(ϕ)
  f = im * s * ipow(ny)
  @inbounds for b in 0:length(ψ) - 1
    v = f * ψ[b + 1]
    tmp[(b ⊻ x) + 1] = isodd(count_ones(b & z)) ? -v : v
  end
  @inbounds for k in eachindex(ψ)
    ψ[k] = c * ψ[k] + tmp[k]
  end
  return ψ
end

"Re ⟨ψ|P|ψ⟩ for the string of masks (x, z, ny)."
function pauli_expect(ψ, (x, z, ny))
  acc = 0.0 + 0im
  @inbounds for b in 0:length(ψ) - 1
    v = conj(ψ[(b ⊻ x) + 1]) * ψ[b + 1]
    acc += isodd(count_ones(b & z)) ? -v : v
  end
  return real(ipow(ny) * acc)
end

"Exact ⟨obs⟩ at t = 0 and after every layer."
function dense_evs(onebitinds, gates, phases, obs)
  terms = [(term_masks(tm, N), real(c)) for (tm, c) in obs.terms]
  value(ψ) = sum(c * pauli_expect(ψ, m) for (m, c) in terms)
  ψ = zeros(ComplexF64, 1 << N)
  ψ[sum((1 << (j - 1) for j in onebitinds); init = 0) + 1] = 1
  tmp = similar(ψ)
  evs = [value(ψ)]
  l = 1
  for g in eachindex(gates)
    apply_rot!(ψ, tmp, pauli_masks(gates[g].symbols, gates[g].qinds), phases[g])
    if g == layer_ends[l]
      push!(evs, value(ψ))
      l += 1
    end
  end
  return evs
end

# == One run ==================================================================

thl_of = Dict(:campspp => campspp_thl, :campssrcpp => campssrcpp_thl, :pp => pp_thl)
budget_of = Dict(:campspp => campspp_Pmax, :campssrcpp => campssrcpp_Pmax, :pp => pp_Pmax)

"""
One run of method m with weight cap w (Inf: none): values from t = 0, the stop flag s
(1 budget, 0 end of circuit, 2 wall time), the switch gate (n_gates if never switched, −1
for :pp), and per layer the number of Pauli strings and their mean weight (NaN before PP).
"""
function run_method(m, w, onebitinds, gates, phases, lends)
  deadline = isinf(run_walltime) ? nothing : time() + run_walltime
  obs = transferredmagnetization(N, onebitinds)
  B = budget_of[m]
  if m == :pp
    _, evs, nps, pws, _ = pauliprop_circuit_dynamics(copy(onebitinds), gates, phases,
      pp_thl, B, obs, nothing; layer_ends = lends, track = true, deadline = deadline,
      max_weight = w)
    s_switch = -1
    pad = 0
  else
    ψ = computationalcamps(N, onebitinds)
    if m == :campspp
      evs, _, bds, nps, pws, _, s_switch, _ = campspp_circuit_dynamics(ψ, campspp_χ,
        campspp_thl, B, gates, phases, obs, nothing;
        layer_ends = lends, track = true, deadline = deadline, max_weight = w)
    else
      evs, _, bds, nps, pws, _, s_switch, _ = campssrcpp_circuit_dynamics(ψ, campssrcpp_χ,
        campssrcpp_camps_thl, campssrcpp_thl, B, gates, phases, obs, nothing;
        criterion = campssrcpp_crit, strategy = campssrcpp_strat, layer_ends = lends,
        hardcap = campssrcpp_hardcap, track = true, deadline = deadline, max_weight = w)
    end
    pad = length(bds) - 1                # the PP hand-over entry sits at layer length(bds) − 1
  end
  NP = [fill(NaN, pad); Float64.(nps)]
  PW = [fill(NaN, pad); Float64.(pws)]
  reached = length(nps) > 1 && last(nps) >= B
  s = reached ? 1 : (length(evs) == length(lends) + 1 ? 0 : 2)
  return (evs = Float64.(evs), s = s, s_switch = s_switch, NP = NP, PW = PW)
end

# == Output files =============================================================

mkpath(outdir)
ref_name = reference == :dense ? "exact dense" :
  "same method at max_weight = $(Int(first(caps))) (convergence estimate; NaN for that run)"
runs_outputs = Dict(m => joinpath(outdir, "runs_weight_xxz_$m.txt") for m in methods)
sum_outputs = Dict(m => joinpath(outdir, "weight_xxz_$m.txt") for m in methods)
evs_outputs = Dict(m => joinpath(outdir, "evs_weight_xxz_$m.txt") for m in methods)
dense_output = joinpath(outdir, "evs_weight_xxz_dense.txt")
for m in methods
  initialize_output(runs_outputs[m],
    "[sample, max_weight ($N = no cap), time (s), GC time (s), stop layer, s (1 budget, 0 end of circuit, 2 wall time), max |err|, mean |err|, |err| at the last layer both recorded, peak n. of Paulis, switch gate ($n_gates = never, -1 = :pp); reference: $ref_name; one block per n]",
    param_info)
  initialize_output(sum_outputs[m],
    "[max_weight ($N = no cap), mean time (s), std. err., mean GC time (s), mean max |err|, std. err., mean mean |err|, mean peak n. of Paulis, n. of runs stopped early (s ≠ 0); over the samples, all kept; reference: $ref_name; one block per n]",
    param_info)
  initialize_output(evs_outputs[m],
    "[layer, ⟨O⟩, ⟨O⟩_ref, err = ⟨O⟩ − ⟨O⟩_ref, n. of Paulis, mean Pauli weight (NaN before PP); O = transferred magnetization; reference: $ref_name; one block per (n, sample, max_weight)]",
    param_info)
end
reference == :dense && initialize_output(dense_output,
  "[layer, exact ⟨O⟩; O = transferred magnetization; one block per (n, sample)]", param_info)

# == Runs =====================================================================

# Warm-up (compilation), untimed: every method on sample 0 (its own draws) at the first
# doping count, with the smallest cap (cheap; the cap is always a Float64)
let n = first(magic_counts), ph = doped_phases(sample_mask(0, n))
  for m in methods
    run_method(m, Float64(minimum(max_weights)), sample_onebitinds(0), gates_ref, ph, layer_ends)
  end
end

log_message("Weight_xxz.jl: $(length(magic_counts)) doping count(s) × $samples sample(s) × \
$(length(methods)) method(s) × $(length(caps)) weight cap(s), N = $N, t = $t, \
reference: $ref_name; runs one after another.")

meanerr(xs) = length(xs) < 2 ? NaN : std(xs) / sqrt(length(xs))
errstat(f, xs) = isempty(xs) ? NaN : f(xs)   # NaN when there is no error estimate

for n in magic_counts
  # rows[m][k]: one NamedTuple per sample, for cap caps[k]
  rows = Dict(m => [Any[] for _ in caps] for m in methods)
  for i in 1:samples
    onebitinds = sample_onebitinds(i)
    phases = doped_phases(sample_mask(i, n))
    gates = gates_ref
    sample_label = ("n" => n, "sample" => i)

    exact = nothing
    if reference == :dense
      exact, t_dense, _... = @timed dense_evs(onebitinds, gates, phases,
        transferredmagnetization(N, onebitinds))
      log_message("n = $n sample $i: dense reference in $(round(t_dense, digits = 2)) s")
      open(dense_output, "a") do io
        println(io, label_header(sample_label, nothing))
        foreach(((l, v),) -> println(io, l - 1, " ", v), enumerate(exact))
        print(io, "\n\n")
      end
    end

    for m in methods
      ref = exact
      for (k, w) in enumerate(caps)
        GC.gc()
        out, t_run, _, t_gc = @timed run_method(m, w, onebitinds, gates, phases, layer_ends)
        # the :maxweight reference run itself has no error estimate
        self_ref = reference == :maxweight && k == 1
        self_ref && (ref = out.evs)
        L = self_ref ? 0 : min(length(out.evs), length(ref))
        abserr = abs.(out.evs[1:L] .- ref[1:L])
        peakNP = maximum(filter(!isnan, out.NP); init = 0.0)
        log_message("n = $n sample $i $m max_weight = $(caplabel(w)): $(round(t_run, digits = 2)) s, \
stop layer $(length(out.evs) - 1) (s = $(out.s)), max |err| = $(errstat(maximum, abserr)), \
peak n. of Paulis $(Int(peakNP))")
        open(evs_outputs[m], "a") do io
          println(io, label_header((sample_label..., "max_weight" => caplabel(w)), nothing))
          for l in 1:length(out.evs)
            r = l <= L ? ref[l] : NaN
            println(io, join(string.((l - 1, out.evs[l], r, out.evs[l] - r, out.NP[l],
              out.PW[l])), " "))
          end
          print(io, "\n\n")
        end
        push!(rows[m][k], (i = i, time = t_run, gc = t_gc, l = length(out.evs) - 1, s = out.s,
          maxerr = errstat(maximum, abserr), meanerr = errstat(mean, abserr),
          lasterr = errstat(last, abserr),
          peakNP = Int(peakNP), s_switch = out.s_switch))
      end
    end
  end

  for m in methods
    open(runs_outputs[m], "a") do io
      println(io, label_header("n" => n, nothing))
      for (k, w) in enumerate(caps), r in rows[m][k]
        println(io, join(string.((r.i, caplabel(w), r.time, r.gc, r.l, r.s, r.maxerr,
          r.meanerr, r.lasterr, r.peakNP, r.s_switch)), " "))
      end
      print(io, "\n\n")
    end
    open(sum_outputs[m], "a") do io
      println(io, label_header("n" => n, nothing))
      for (k, w) in enumerate(caps)
        rs = rows[m][k]
        ts = [r.time for r in rs]
        es = [r.maxerr for r in rs]
        println(io, join(string.((caplabel(w), mean(ts), meanerr(ts), mean(r.gc for r in rs),
          mean(es), meanerr(es), mean(r.meanerr for r in rs), mean(r.peakNP for r in rs),
          count(r -> r.s != 0, rs))), " "))
      end
      print(io, "\n\n")
    end
  end
end
log_message("Weight_xxz.jl: done → $outdir")
