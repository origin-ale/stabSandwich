using CampsPP
using CampsPP.DisentangleCAMPS
using ITensors, ITensorMPS

import PauliPropagation as pp

using Statistics
using Random: MersenneTwister

@isdefined(ScriptSetup) || include(joinpath(@__DIR__, "scripts", "ScriptSetup.jl"))
using .ScriptSetup

# Method comparison on the self-dual kicked Ising model (KIM) near its Clifford point, with
# periodic boundaries, from the Néel state (test/CONVENTIONS.md §2 "Kicked Ising"). Runs are
# over (ε_Y, ε_Z) pairs: ε_Z is the deviation of the Z kicks from the Clifford point, ε_Y that
# of the Y kicks from the self-dual point. A run is one (pair, method, sample i): ⟨O⟩ at t = 0
# and after every layer, until the method reaches its budget (checked at layer ends), the cap
# t_max or the run's wall time run_walltime. O is one Pauli string P = ∏_k σ_k on sites s_k
# (observable = :string; obs_paulis, obs_sites; default Z_1 Z_{N÷2+1}) or the parity sum
# X^⊗N + Y^⊗N + Z^⊗N (observable = :parities). All runs are scheduled at once, one per Julia
# thread (-t); results don't depend on the thread count unless a run hits its wall time.
# The runs are not timed. :camps and :campssrcpp record ⟨ψ|O|ψ⟩/⟨ψ|ψ⟩ (their truncating CAMPS
# part is not renormalised) and write its discarded weight 1 − ‖ψ‖²/‖ψ(0)‖² as DW resource files.
# E.g.
#   julia --project=. -t 4 Dynamics_kim.jl N=16 εYs=0,0.05 εZs=0.05,0.05
#   julia --project=. Dynamics_kim.jl observable=string obs_paulis=Y obs_sites=1,2,3,4 N=4

# == Parameters ===============================================================
# Override from the command line as key=value (`help` lists them); lists are
# comma-separated, without spaces, e.g.
#   julia --project=. Dynamics_kim.jl methods=campssrcpp,pp εYs=0,0.05 εZs=0.05,0.05
params = @parameters begin
  # Methods to run, in output-column order. Available: :campssrcpp (CAMPS-PP with the
  # search disentangler), :campspp (CAMPS-PP, analytical disentangling), :camps (CAMPS),
  # :mps (MPS), :pp (PP)
  methods = [:campssrcpp, :pp]

  N = 16 # System size (periodic chain)
  # Layer cap: a run that never reaches its budget stops after t_max layers. Needed
  # because at (ε_Y, ε_Z) = (0, 0) PP keeps one Pauli string and CAMPS-PP never switches.
  t_max = 2N

  # Pairs (ε_Y, ε_Z), zipped (pair p = (εYs[p], εZs[p])), run in the order given; equal
  # lengths, no pair twice. ε_Z: deviation of the Z kicks from the Clifford point; ε_Y:
  # deviation of the Y kicks from the self-dual point. Default: the 5×5 grid
  # ε_Y, ε_Z ∈ {0, π/128, π/64, 3π/128, π/32}, ε_Y outer, ε_Z inner
  εZs = π/128 .* [0, 1, 2, 3, 4, 0, 1, 2, 3, 4, 0, 1, 2, 3, 4, 0, 1, 2, 3, 4, 0, 1, 2, 3, 4]
  εYs = π/128 .* [0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 4, 4, 4, 4, 4]
  # Observable: :string (the Pauli string P of obs_sites, obs_paulis) or :parities
  # (X^⊗N + Y^⊗N + Z^⊗N; obs_sites and obs_paulis unused)
  observable = :parities
  obs_sites = [1, N ÷ 2+1] # used with :string; one Pauli, or one per site
  obs_paulis = [:Z, :Z] # used with :string; one Pauli, or one per site
  # :uniform: ε_Z,j = ε_Z and ε_Y,j = ε_Y on every qubit (needs samples = 1). :random:
  # sample i ≥ 1 at pair (ε_Y, ε_Z) draws w ∈ [−1, 1]^2N from seed
  # hash((rng_seed + i, ε_Y, ε_Z)), u = w[1:N], v = w[N+1:2N], and uses ε_Z,j = ε_Z·u_j,
  # ε_Y,j = ε_Y·v_j (independent across pairs, shared across methods)
  eps_mode = :uniform
  samples = 1
  rng_seed = 100

  # Wall time per run (s), from when the run starts executing; Inf = no limit. Checked at
  # layer ends only, so a run can overshoot by one layer's work. A run stopped on it is kept
  # (s = 2 in layers_kim_<m>.txt)
  run_walltime = 7000.0 # Finish all 125 default all-method runs by Monday, starting job on Friday

  # CAMPS-PP with the search disentangler (campssrc, then PP)
  campssrcpp_χ = 128 # Bond dimension (after the layer-end disentangler) that triggers PP
  campssrcpp_camps_thl = 1e-12 # SVD threshold of the CAMPS part
  campssrcpp_crit = :chi3 # Entanglement criterion of the CAMPS part (:chi3 or :entangle)
  campssrcpp_strat = :snake # Disentangler strategy of the CAMPS part (:snake or :brickwork)
  campssrcpp_thl = 1e-8 # Threshold for truncation during PP (> 0)
  campssrcpp_Pmax = 100_000_000 # Budget: stop once PP has ≥ this many Pauli strings
  # Hard cap: campssrcpp_χ also bounds the bond dimension inside a layer. After a gate that
  # brings it to ≥ campssrcpp_χ, the layer-end disentangler runs once; if the bond dimension
  # is still ≥ campssrcpp_χ, PP takes over from the next gate (switch inside the layer)
  campssrcpp_hardcap = true

  # CAMPS-PP (sandwich, ie. s-)
  campspp_χ = 128 # s-CAMPS bond dimension that triggers s-PP
  campspp_thl = 1e-8 # Threshold for truncation during s-PP (> 0)
  campspp_Pmax = 100_000_000 # Budget: stop once s-PP has ≥ this many Pauli strings

  # CAMPS
  camps_thl = 1e-12 # CAMPS SVD truncation threshold
  camps_crit = :chi3 # CAMPS entanglement criterion (:chi3 or :entangle)
  camps_strat = :snake # CAMPS disentangler strategy (:snake or :brickwork)
  camps_χmax = 128 # Budget: stop once the bond dimension is ≥ this

  # MPS
  mps_thl = 1e-8 # MPS SVD truncation threshold
  mps_χmax = 128 # Budget: stop once the bond dimension is ≥ this

  # Pauli propagation
  pp_thl = 1e-8 # Threshold for truncation during PP (> 0)
  pp_Pmax = 100_000_000 # Budget: stop once PP has ≥ this many Pauli strings

  # BLAS and Strided threads per run. Runs go in parallel on the Julia threads (-t); memory
  # grows with the number of concurrent PP runs, each holding up to its Pmax strings
  blas_threads = 1

  outdir = observable == :parities ? "output/Dynamics_kim_parities" : "output/Dynamics_kim"
end

# == Validation (before any output) ===========================================

all_methods = [:campssrcpp, :campspp, :camps, :mps, :pp]
let unknown = setdiff(methods, all_methods)
  isempty(unknown) || error("Unrecognised method(s): $unknown")
end
isempty(methods) && error("No methods selected to run")
allunique(methods) || error("Repeated method(s) in $methods")
eps_mode in (:uniform, :random) ||
  error("eps_mode must be :uniform or :random, got :$eps_mode")
samples >= 1 || error("Need at least 1 sample, got samples = $samples")
eps_mode == :uniform && samples != 1 &&
  error("eps_mode = :uniform needs samples = 1 (every sample would be the same), got samples = $samples")
isempty(εYs) && isempty(εZs) && error("No pairs given: εYs and εZs are empty")
isempty(εYs) && error("No εYs given")
isempty(εZs) && error("No εZs given")
length(εYs) == length(εZs) ||
  error("εYs and εZs must have the same length (they are zipped into pairs), got $(length(εYs)) and $(length(εZs))")
εYs = Float64.(εYs)
εZs = Float64.(εZs)
pairs_ = collect(zip(εYs, εZs))
allunique(pairs_) || error("Repeated pair(s) (ε_Y, ε_Z) in εYs = $εYs, εZs = $εZs")
observable in (:string, :parities) ||
  error("observable must be :string or :parities, got :$observable")
if observable == :string
  isempty(obs_sites) && error("No obs_sites given (observable = :string)")
  allunique(obs_sites) || error("Repeated site(s) in obs_sites = $obs_sites")
  all(in(1:N), obs_sites) || error("obs_sites must lie in 1:N = 1:$N, got $obs_sites")
  all(in((:X, :Y, :Z)), obs_paulis) ||
    error("obs_paulis entries must be X, Y or Z (upper case), got $obs_paulis")
  length(obs_paulis) in (1, length(obs_sites)) ||
    error("obs_paulis must have 1 entry or one per site of obs_sites ($(length(obs_sites))), got $(length(obs_paulis))")
end
for (m, name, thl) in ((:campssrcpp, "campssrcpp_thl", campssrcpp_thl),
                       (:campspp, "campspp_thl", campspp_thl), (:pp, "pp_thl", pp_thl))
  m in methods && !(thl > 0) &&
    error("$name must be > 0 (PP takes the Clifford gates as generic rotations), got $thl")
end
:campssrcpp in methods &&
  !(campssrcpp_χ isa Integer && !(campssrcpp_χ isa Bool) && campssrcpp_χ >= 1) &&
  error("campssrcpp_χ must be an integer ≥ 1, got $campssrcpp_χ")
t_max >= 1 || error("t_max must be ≥ 1, got $t_max")
run_walltime > 0 || error("run_walltime must be > 0 (s; Inf = no limit), got $run_walltime")

budget_names = Dict(:campssrcpp => "campssrcpp_Pmax", :campspp => "campspp_Pmax",
  :camps => "camps_χmax", :mps => "mps_χmax", :pp => "pp_Pmax")
budgets = Dict(:campssrcpp => campssrcpp_Pmax, :campspp => campspp_Pmax,
  :camps => camps_χmax, :mps => mps_χmax, :pp => pp_Pmax)
for m in methods
  b = budgets[m]
  (b isa Integer && !(b isa Bool) && b >= 2) ||
    error("$(budget_names[m]) must be an integer ≥ 2, got $b")
end

setup_threads(blas_threads)

# Threshold exponent of each method, appended to its expectation-value file names ("exact"
# for a threshold ≤ 0, which truncates nothing)
thl_exp(thl) = thl <= 0 ? "exact" : abs(round(Int, log10(thl)))
thl_methods = Dict(:campssrcpp => campssrcpp_thl, :campspp => campspp_thl,
  :camps => camps_thl, :mps => mps_thl, :pp => pp_thl)

param_info = param_header(params; exclude = (:outdir,))

# The observable's label in the headers (`<obs>`) and its expectation-value symbol
obs_paulis_full = length(obs_paulis) == 1 ? fill(only(obs_paulis), length(obs_sites)) : obs_paulis
obs_label, ev_name = observable == :string ?
  ("P = " * join(string.(obs_paulis_full, obs_sites), " "), "⟨P⟩") :
  ("O = X_all + Y_all + Z_all", "⟨O⟩")

# == Output files =============================================================

mkpath(outdir)
layers_output = joinpath(outdir, "layers_kim.txt")
runs_output = joinpath(outdir, "runs_kim.txt")
eps_output = joinpath(outdir, "eps_kim.txt")
switch_outputs = Dict(m => joinpath(outdir, "$(m)_switch_kim.txt") for m in (:campssrcpp, :campspp))
resources_prefix = joinpath(outdir, "resources_kim_")
evs_prefix = joinpath(outdir, "evs_kim_")

# A run is one (pair, method, sample i); within a pair and method, run r = sample i
initialize_output(runs_output, "[run, sample, observable $obs_label]", param_info)
save_columns(runs_output, collect(1:samples), collect(1:samples))

eps_mode == :random && initialize_output(eps_output,
  "[sample i, u_1 … u_N (ε_Z,j = ε_Z·u_j), v_1 … v_N (ε_Y,j = ε_Y·v_j); one block per pair]",
  param_info)

# Per-method summary columns, one entry per pair: mean, std. err., q1, median, q3, min, max
stat_names = (:mean, :err, :q1, :med, :q3, :min, :max)
layer_stats = Dict(m => Dict(s => Float64[] for s in stat_names) for m in methods)

"Push the seven statistics of `xs` (every run) onto `stats[m]`."
function push_stats!(stats, m, xs)
  q1, med, q3 = quantiles(xs)
  vals = (mean(xs), std(xs) / sqrt(length(xs)), q1, med, q3, minimum(xs), maximum(xs))
  for (s, v) in zip(stat_names, vals)
    push!(stats[m][s], v)
  end
end

"Rewrite the summary table: x columns ε_Y ε_Z (the pairs done so far), seven columns per method."
function write_summary(file, what, stats, npairs)
  initialize_output(file,
    "[ε_Y, ε_Z, then per method: $what mean, std. err., q1, median, q3, min, max; over every run]",
    param_info)
  save_columns(file, εYs[1:npairs], εZs[1:npairs],
    (stats[m][s] for m in methods for s in stat_names)...)
end

# Resource files, as in Comptime_prob_tm.jl
bd_methods = [m for m in methods if m in (:campssrcpp, :campspp, :camps)]
pp_methods = [m for m in methods if m in (:campssrcpp, :campspp, :pp)]
# Discarded weight 1 − ‖ψ‖²/‖ψ(0)‖² of the truncating CAMPS part (campssrc), rows as bd
dw_methods = [m for m in methods if m in (:campssrcpp, :camps)]
resource_kinds = [("bd", "bond dim.", bd_methods), ("NP", "n. of Paulis", pp_methods),
  ("PW", "avg. Pauli weight", pp_methods), ("PC", "avg. |Pauli coeff.|", pp_methods),
  ("DW", "discarded weight", dw_methods)]
res_outputs = Dict((k, m) => resources_prefix * "$(k)_$m.txt"
  for (k, _, ms) in resource_kinds for m in ms)
res_full_outputs = Dict((k, m) => resources_prefix * "$(k)_full_$m.txt"
  for (k, _, ms) in resource_kinds for m in ms)
res_peak_outputs = Dict((k, m) => resources_prefix * "$(k)_peak_$m.txt"
  for (k, _, ms) in resource_kinds for m in ms)
for (k, name, ms) in resource_kinds, m in ms
  initialize_output(res_outputs[(k, m)], "[layer, mean $name, std. err., max-run $name, n. of runs, q1, median, q3, min, max; one block per pair]", param_info)
  initialize_output(res_full_outputs[(k, m)], "[layer, $name; one block per run (# sample r), one set per pair]", param_info)
  initialize_output(res_peak_outputs[(k, m)], "[run, peak $name; one block per pair]", param_info)
end

layers_full_outputs = Dict(m => joinpath(outdir, "layers_kim_$m.txt") for m in methods)
evs_outputs = Dict(m => evs_prefix * "$(m)_$(thl_exp(thl_methods[m])).txt" for m in methods)
evs_full_outputs = Dict(m => evs_prefix * "$(m)_$(thl_exp(thl_methods[m]))_full.txt" for m in methods)
for m in methods
  initialize_output(layers_full_outputs[m], "[run, stop layer l, s (1 = budget $(budget_names[m]) reached at l, 0 = stopped on the cap t_max, 2 = stopped on the wall time run_walltime); one block per pair]", param_info)
  initialize_output(evs_outputs[m], "[layer, mean $ev_name, std. err., over the runs that recorded the layer, $obs_label; one block per pair]", param_info)
  initialize_output(evs_full_outputs[m], "[layer, $ev_name ($obs_label); one block per run (# sample r), one set per pair]", param_info)
end

layer_ends = kicked_ising_layerends(N, t_max)
n_gates = last(layer_ends)
:campssrcpp in methods && initialize_output(switch_outputs[:campssrcpp],
  "[run, switch gate (last gate applied in CAMPS; PP starts at the next one; $n_gates = never switched), PP stop gate; one block per pair]",
  param_info)
:campspp in methods && initialize_output(switch_outputs[:campspp],
  "[run, switch gate (last gate applied in CAMPS; PP starts at the next one; $n_gates = never switched), n. of magic qubits k at the switch, PP stop gate; one block per pair]",
  param_info)

# == Helpers ==================================================================

"w ∈ [−1, 1]^2N of sample i ≥ 1 at pair (εY, εZ) (`:random`): u = w[1:N], v = w[N+1:2N]."
sample_w(i, εY, εZ) = 2 .* rand(MersenneTwister(hash((rng_seed + i, εY, εZ))), 2N) .- 1

"Per-qubit deviations (ε_Z,j, ε_Y,j) of sample i at pair (εY, εZ)."
function sample_eps(i, εY, εZ)
  eps_mode == :uniform && return fill(εZ, N), fill(εY, N)
  w = sample_w(i, εY, εZ)
  return εZ .* w[1:N], εY .* w[N+1:2N]
end

neel_ones = collect(2:2:N)

"The PP sum with the single term 1.0·∏_k σ_k on sites s_k (`paulis` one per site)."
string_obs(N, paulis, sites) = pp.PauliSum(N) + pp.PauliString(N, paulis, sites, 1.0)

"The PP sum 1.0·X^⊗N + 1.0·Y^⊗N + 1.0·Z^⊗N."
function parity_obs(N)
  O = pp.PauliSum(N)
  for σ in (:X, :Y, :Z)
    O += pp.PauliString(N, fill(σ, N), collect(1:N), 1.0)
  end
  return O
end

"The observable O of the runs (a new sum per call)."
run_obs() = observable == :string ? string_obs(N, obs_paulis_full, obs_sites) : parity_obs(N)

function neel_mps()
  strs = fill("0", N)
  strs[neel_ones] .= "1"
  return MPS(siteinds("Qubit", N), strs)
end

"""
One run of method m at pair p, sample i: builds its own circuit, state and observable, takes
its deadline when it starts, and returns its values, stop layer, flag s (1 budget, 0 cap,
2 wall time), resources (kind => per-layer vector, row l + 1 = layer l) and, for CAMPS-PP,
its switch row.
"""
function run_method(m, p, i)
  deadline = isinf(run_walltime) ? nothing : time() + run_walltime
  εY, εZ = pairs_[p]
  εZv, εYv = sample_eps(i, εY, εZ)
  gates, phases = kicked_ising_circuit(εZv, t_max, N; εY = εYv)
  obs = run_obs()
  B = budgets[m]
  res = Dict{String, AbstractVector}()
  switch = nothing
  if m == :campssrcpp || m == :campspp
    ψ = computationalcamps(N, neel_ones)
    if m == :campssrcpp
      # Values normalised by ⟨ψ|ψ⟩ (the driver's default normalized = true)
      evs, tstop, bds, nps, pws, pcs, s_switch, dws = campssrcpp_circuit_dynamics(ψ, campssrcpp_χ,
        campssrcpp_camps_thl, campssrcpp_thl, B, gates, phases, obs, nothing;
        criterion = campssrcpp_crit, strategy = campssrcpp_strat, layer_ends = layer_ends,
        hardcap = campssrcpp_hardcap, track = true, deadline = deadline)
      switch = (s_switch, tstop)
      res["DW"] = dws
    else
      evs, tstop, bds, nps, pws, pcs, s_switch, k_switch = campspp_circuit_dynamics(ψ,
        campspp_χ, campspp_thl, B, gates, phases, obs, nothing;
        layer_ends = layer_ends, track = true, deadline = deadline)
      switch = (s_switch, k_switch, tstop)
    end
    # PP starts one past the last CAMPS-recorded layer; pad so that row l + 1 is layer l
    pad = fill(missing, length(bds) - 1)
    res["bd"] = bds
    res["NP"] = [pad; nps]
    res["PW"] = [pad; pws]
    res["PC"] = [pad; pcs]
    # The hand-over entry (the observable's strings) is < B, so a run that never switched,
    # or whose PP part was not started, has not reached its budget
    reached = length(nps) > 1 && last(nps) >= B
  elseif m == :camps
    ψ = computationalcamps(N, neel_ones)
    # Values normalised by ⟨ψ|ψ⟩ (the driver's default normalized = true)
    _, _, evs, bds, dws = campssrc_circuit_dynamics(ψ, gates, phases, camps_thl, obs, nothing;
      criterion = camps_crit, strategy = camps_strat, layer_ends = layer_ends, track = true,
      χmax = B, deadline = deadline)
    res["bd"] = bds
    res["DW"] = dws
    reached = last(bds) >= B
  elseif m == :mps
    ψ, evs = mps_circuit_dynamics(neel_mps(), gates, phases, mps_thl, obs, nothing;
      layer_ends = layer_ends, χmax = B, deadline = deadline)
    reached = maxlinkdim(ψ) >= B
  else
    _, evs, nps, pws, pcs = pauliprop_circuit_dynamics(copy(neel_ones), gates, phases,
      pp_thl, B, obs, nothing; layer_ends = layer_ends, track = true, deadline = deadline)
    res["NP"] = nps; res["PW"] = pws; res["PC"] = pcs
    reached = last(nps) >= B
  end
  l = length(evs) - 1
  s = reached ? 1 : (l == t_max ? 0 : 2)
  return (evs = Float64.(evs), l = l, s = s, res = res, switch = switch)
end

"""
Profile block: per layer 0 … (deepest recorded), the mean of the observable and its standard
error over the runs that recorded the layer (NaN mean if none, NaN error below two).
"""
function save_profile(file, label, evs_runs)
  deepest = maximum(length, evs_runs) - 1
  open(file, "a") do io
    println(io, CampsPP.label_header(label, nothing))
    for l in 0:deepest
      xs = Float64[evs[l + 1] for evs in evs_runs if length(evs) > l]
      fields = Any[l, isempty(xs) ? NaN : mean(xs),
                   length(xs) < 2 ? NaN : std(xs) / sqrt(length(xs))]
      println(io, join(string.(fields), " "))
    end
    print(io, "\n\n")
  end
end

""" Indices of the runs whose expectation values in `as` and `bs` differ by more than `atol` at some \
layer that both recorded. """
mismatched_runs(as, bs; atol) = [r for r in eachindex(as, bs)
  if !all(isapprox.(as[r][1:min(end, length(bs[r]))], bs[r][1:min(end, length(as[r]))]; atol = atol))]

# == Runs =====================================================================
# Every (pair, method, sample) is a task, all scheduled at once on the Julia threads. The
# main task writes the pairs in order, each once all its runs have finished; files are thus
# the same at any thread count (unless a run stops on its wall time).

n_runs = length(pairs_) * length(methods) * samples
log_message("Dynamics_kim.jl: $(length(pairs_)) pair(s) × $(length(methods)) method(s) × \
$samples sample(s) = $n_runs runs on $(Threads.nthreads()) Julia thread(s), N = $N, \
t_max = $t_max, BLAS/Strided threads per run: $blas_threads.")

prog_lock = ReentrantLock()
ndone = Ref(0)

tasks = Dict{Tuple{Int, Symbol, Int}, Task}()
for p in eachindex(pairs_), m in methods, i in 1:samples
  tasks[(p, m, i)] = Threads.@spawn begin
    out = run_method(m, p, i)
    lock(prog_lock) do
      ndone[] += 1
      log_message("run $(ndone[])/$n_runs done: (ε_Y, ε_Z) = $(pairs_[p]), $m, sample $i, \
stop layer $(out.l) (s = $(out.s))")
    end
    out
  end
end

for (p, (εY, εZ)) in enumerate(pairs_)
  label = ("ε_Y" => εY, "ε_Z" => εZ)
  # Must fetch this pair's own tasks, all of them before anything of the pair is written: a
  # pair is written only once all its runs have finished. The byte-identity test
  # (TestKimScript.jl run 9) can't catch a wrong wait here (step-4 mutant S_PAIR_WRITE), so
  # keep this when refactoring.
  outs_by_method = Dict(m => [fetch(tasks[(p, m, i)]) for i in 1:samples] for m in methods)

  if eps_mode == :random
    open(eps_output, "a") do io
      println(io, CampsPP.label_header(label, nothing))
      for i in 1:samples
        println(io, i, " ", join(string.(sample_w(i, εY, εZ)), " "))
      end
      print(io, "\n\n")
    end
  end

  evs_by_method = Dict{Symbol, Vector{Vector{Float64}}}()
  for m in methods
    outs = outs_by_method[m]
    B = budgets[m]
    stop_layers = [o.l for o in outs]
    stop_flags = [o.s for o in outs]
    evs_runs = [o.evs for o in outs]

    ncap = count(==(0), stop_flags)
    ncap > 0 && log_message("(ε_Y, ε_Z) = ($εY, $εZ) $m: $ncap of $samples runs stopped on the cap t_max = $t_max without reaching $(budget_names[m]) = $B")
    nwall = count(==(2), stop_flags)
    nwall > 0 && log_message("(ε_Y, ε_Z) = ($εY, $εZ) $m: $nwall of $samples runs stopped on the wall time run_walltime = $run_walltime s")

    push_stats!(layer_stats, m, Float64.(stop_layers))
    save_per_sample(layers_full_outputs[m], nothing, label, stop_layers, stop_flags)
    save_profile(evs_outputs[m], label, evs_runs)
    save_full_samples(evs_full_outputs[m], nothing, label, stack_samples(evs_runs))
    for (k, _, ms) in resource_kinds
      m in ms || continue
      res = AbstractVector[o.res[k] for o in outs]
      save_stats_maxcol(res_outputs[(k, m)], res, nothing, label)
      save_full_samples(res_full_outputs[(k, m)], nothing, label, stack_samples(res))
      save_peaks(res_peak_outputs[(k, m)], res, nothing, label)
    end
    if m in (:campssrcpp, :campspp)
      cols = [[o.switch[c] for o in outs] for c in eachindex(first(outs).switch)]
      save_per_sample(switch_outputs[m], nothing, label, cols...)
    end
    evs_by_method[m] = evs_runs
  end

  # == Cross-checks: the first method against each other one, on the layers both recorded
  m1 = first(methods)
  for m in methods[2:end]
    a, b = evs_by_method[m1], evs_by_method[m]
    bad = mismatched_runs(a, b; atol = 1e-6)
    isempty(bad) && continue
    log_message("WARNING: (ε_Y, ε_Z) = ($εY, $εZ) $m1 and $m do not match (runs $bad)")
    println("-"^32)
    for r in bad
      println("$(a[r])\n$(b[r])\n")
    end
    println("-"^32)
  end

  write_summary(layers_output, "stop layer", layer_stats, p)
end
