using CampsPP: initialize_output, label_header, save_full_samples, stack_samples, log_message

using Statistics
using Random: MersenneTwister

@isdefined(ScriptSetup) || include(joinpath(@__DIR__, "scripts", "ScriptSetup.jl"))
using .ScriptSetup

# Exact dense reference for the Dynamics_kim.jl runs (test/CONVENTIONS.md §2 "dense_kim.jl"):
# ⟨O⟩ of the self-dual kicked Ising model near its Clifford point (periodic chain, Néel
# initial state) at t = 0 and after every layer 1 … t_max, on a full state vector, for the
# same (ε_Y, ε_Z) pairs, observables and :random draws as Dynamics_kim.jl. Each layer is a
# diagonal part (ZZ bonds, Z kicks) and the Y kicks through two fast Walsh–Hadamard
# transforms: O(N 2^N) per layer, in place. The circuit is built from §2's definitions, not
# from CampsPP's builders or simulators. Memory per run: 3 vectors of 2^N ComplexF64
# (N = 20: 50 MB; N = 24: 0.8 GB); runs go in parallel, one per Julia thread (-t). E.g.
#   julia --project=. -t 4 dense_kim.jl N=20
#   julia --project=. dense_kim.jl N=8 observable=string obs_paulis=Z obs_sites=1,5

# == Parameters ===============================================================
# Override from the command line as key=value (`help` lists them); lists are
# comma-separated, without spaces. Defaults, meaning and draws as in Dynamics_kim.jl
params = @parameters begin
  N = 16 # System size (periodic chain)
  t_max = 2N # Layers recorded: 0 … t_max

  # Pairs (ε_Y, ε_Z), zipped (pair p = (εYs[p], εZs[p])), run in the order given; equal
  # lengths, no pair twice. Default: the 5×5 grid ε_Y, ε_Z ∈ {0, π/128, π/64, 3π/128, π/32},
  # ε_Y outer, ε_Z inner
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
  # ε_Y,j = ε_Y·v_j (the same draws as Dynamics_kim.jl's sample i)
  eps_mode = :uniform
  samples = 1
  rng_seed = 100

  outdir = observable == :parities ? "output/Dynamics_kim_dense_parities" : "output/Dynamics_kim_dense"
end

# == Validation (before any output) ===========================================

N >= 1 || error("N must be ≥ 1, got $N")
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
t_max >= 1 || error("t_max must be ≥ 1, got $t_max")

param_info = param_header(params; exclude = (:outdir,))

# The observable's label in the headers (`<obs>`) and its expectation-value symbol
obs_paulis_full = length(obs_paulis) == 1 ? fill(only(obs_paulis), length(obs_sites)) : obs_paulis
obs_label, ev_name = observable == :string ?
  ("P = " * join(string.(obs_paulis_full, obs_sites), " "), "⟨P⟩") :
  ("O = X_all + Y_all + Z_all", "⟨O⟩")

# == Output files =============================================================

mkpath(outdir)
eps_output = joinpath(outdir, "eps_kim.txt")
evs_output = joinpath(outdir, "evs_kim_dense_exact.txt")
evs_full_output = joinpath(outdir, "evs_kim_dense_exact_full.txt")

eps_mode == :random && initialize_output(eps_output,
  "[sample i, u_1 … u_N (ε_Z,j = ε_Z·u_j), v_1 … v_N (ε_Y,j = ε_Y·v_j); one block per pair]",
  param_info)
initialize_output(evs_output, "[layer, mean $ev_name, std. err., over the runs that recorded the layer, $obs_label; one block per pair]", param_info)
initialize_output(evs_full_output, "[layer, $ev_name ($obs_label); one block per run (# sample r), one set per pair]", param_info)

# == Draws (as Dynamics_kim.jl) ===============================================

"w ∈ [−1, 1]^2N of sample i ≥ 1 at pair (εY, εZ) (`:random`): u = w[1:N], v = w[N+1:2N]."
sample_w(i, εY, εZ) = 2 .* rand(MersenneTwister(hash((rng_seed + i, εY, εZ))), 2N) .- 1

"Per-qubit deviations (ε_Z,j, ε_Y,j) of sample i at pair (εY, εZ)."
function sample_eps(i, εY, εZ)
  eps_mode == :uniform && return fill(εZ, N), fill(εY, N)
  w = sample_w(i, εY, εZ)
  return εZ .* w[1:N], εY .* w[N+1:2N]
end

# == Dense simulation =========================================================
# Basis index b = Σ_j b_j 2^(j−1) (qubit 1 = least significant bit), stored at ψ[b + 1];
# z_j(b) = 1 − 2 b_j is the Z_j eigenvalue. Gates are exp(iϕP).
#
# One layer is U = U_Y U_D with
#   U_D = ∏_bonds exp(−iπ/4 Z_i Z_k) ∏_j exp(iϕ_j^Z Z_j)       (diagonal),
#   U_Y = ⊗_j exp(iϕ_j^Y Y_j) = S^⊗N H^⊗N D_Y H^⊗N S†^⊗N,
# since Y = S X S† and X = H Z H, with D_Y = ⊗_j exp(iϕ_j^Y Z_j). The code evolves
# φ = S†^⊗N ψ, in which the layer is H^⊗N D_Y H^⊗N U_D (S† U_D S = U_D: both diagonal).
# H^⊗N = W / 2^(N/2) with W the unnormalised Walsh–Hadamard transform; the two factors
# 2^(−N/2) go into D_Y. Values use ψ_b = i^popcount(b) φ_b.

"Bonds of the periodic chain (§2): (j, j+1) for j = 1 … N−1, and (1, N) for N ≥ 3."
kim_bonds(N) = [[(j, j + 1) for j in 1:N-1]; N >= 3 ? [(1, N)] : Tuple{Int, Int}[]]

"z_j(b) for qubit j of basis index b."
zval(b, j) = isodd(b >> (j - 1)) ? -1 : 1

"""
Phase vectors of one run: U_D and D_Y / 2^N (diagonals over b = 0 … 2^N − 1), from the
per-qubit deviations εZv, εYv on N qubits (ϕ_j = −(π/2 + ε_j)/2).
"""
function layer_phases(εZv, εYv, N)
  ϕZ = [-(π/2 + ε) / 2 for ε in εZv]
  ϕY = [-(π/2 + ε) / 2 for ε in εYv]
  bonds = kim_bonds(N)
  D = Vector{ComplexF64}(undef, 1 << N)
  DY = Vector{ComplexF64}(undef, 1 << N)
  scale = 1 / 2.0^N
  for b in 0:(1 << N) - 1
    θ = 0.0
    for (i, k) in bonds
      θ += -π/4 * zval(b, i) * zval(b, k)
    end
    θY = 0.0
    for j in 1:N
      θ += ϕZ[j] * zval(b, j)
      θY += ϕY[j] * zval(b, j)
    end
    D[b + 1] = cis(θ)
    DY[b + 1] = scale * cis(θY)
  end
  return D, DY
end

"In-place unnormalised fast Walsh–Hadamard transform: v ← W v, W = [1 1; 1 −1]^⊗N."
function fwht!(v::AbstractVector)
  n = length(v)
  h = 1
  @inbounds while h < n
    for i in 0:2h:n-1
      for j in i+1:i+h
        a, c = v[j], v[j + h]
        v[j] = a + c
        v[j + h] = a - c
      end
    end
    h <<= 1
  end
  return v
end

"One KIM layer on φ (the S†^⊗N frame): φ ← H^⊗N D_Y H^⊗N U_D φ."
function layer!(φ, D, DY)
  φ .*= D
  fwht!(φ)
  φ .*= DY
  fwht!(φ)
  return φ
end

"i^k for an integer k."
ipow(k) = (1.0 + 0im, 0.0 + 1im, -1.0 + 0im, 0.0 - 1im)[mod(k, 4) + 1]

"""
⟨ψ|P|ψ⟩ for the Pauli string with flip mask x, sign mask z and ny Y's, on ψ = S^⊗N φ.
P|b⟩ = i^ny (−1)^popcount(b & z) |b ⊻ x⟩ (Y = iXZ), so
⟨ψ|P|ψ⟩ = Σ_b conj(ψ_{b⊻x}) i^ny (−1)^popcount(b & z) ψ_b. Real part.
"""
function pauli_expect(φ, x, z, ny)
  acc = 0.0 + 0im
  @inbounds for b in 0:length(φ) - 1
    c = b ⊻ x
    ψb = ipow(count_ones(b)) * φ[b + 1]
    ψc = ipow(count_ones(c)) * φ[c + 1]
    term = conj(ψc) * ψb
    acc += isodd(count_ones(b & z)) ? -term : term
  end
  return real(ipow(ny) * acc)
end

"(x, z, ny) of ∏_k σ_k on sites s_k."
function pauli_masks(paulis, sites)
  x = 0; z = 0; ny = 0
  for (σ, s) in zip(paulis, sites)
    bit = 1 << (s - 1)
    σ in (:X, :Y) && (x |= bit)
    σ in (:Z, :Y) && (z |= bit)
    σ == :Y && (ny += 1)
  end
  return x, z, ny
end

all_ones = (1 << N) - 1
obs_terms = observable == :string ? [pauli_masks(obs_paulis_full, obs_sites)] :
  [(all_ones, 0, 0), (all_ones, all_ones, N), (0, all_ones, 0)]   # X^⊗N, Y^⊗N, Z^⊗N

obs_value(φ) = sum(pauli_expect(φ, t...) for t in obs_terms)

"One run at pair p, sample i: ⟨·⟩ at layers 0 … t_max."
function run_dense(p, i)
  εY, εZ = pairs_[p]
  εZv, εYv = sample_eps(i, εY, εZ)
  D, DY = layer_phases(εZv, εYv, N)
  # Néel state: qubit j in |1⟩ for even j; φ = S†^⊗N ψ (a global phase, irrelevant here, but
  # kept exact)
  b0 = sum((1 << (j - 1) for j in 2:2:N); init = 0)
  φ = zeros(ComplexF64, 1 << N)
  φ[b0 + 1] = ipow(-count_ones(b0))
  evs = Vector{Float64}(undef, t_max + 1)
  evs[1] = obs_value(φ)
  for l in 1:t_max
    layer!(φ, D, DY)
    evs[l + 1] = obs_value(φ)
  end
  return evs
end

"""
Profile block: per layer 0 … t_max, the mean of the observable and its standard error over
the runs (NaN error below two), as Dynamics_kim.jl's profile.
"""
function save_profile(file, label, evs_runs)
  deepest = maximum(length, evs_runs) - 1
  open(file, "a") do io
    println(io, label_header(label, nothing))
    for l in 0:deepest
      xs = Float64[evs[l + 1] for evs in evs_runs if length(evs) > l]
      fields = Any[l, isempty(xs) ? NaN : mean(xs),
                   length(xs) < 2 ? NaN : std(xs) / sqrt(length(xs))]
      println(io, join(string.(fields), " "))
    end
    print(io, "\n\n")
  end
end

# == Runs =====================================================================
# Every (pair, sample) is a task, all scheduled at once on the Julia threads, each run
# single-threaded. The main task writes the pairs in order, each once all its runs have
# finished, so files are the same at any thread count.

n_runs = length(pairs_) * samples
log_message("dense_kim.jl: $(length(pairs_)) pair(s) × $samples sample(s) = $n_runs runs on \
$(Threads.nthreads()) Julia thread(s), N = $N, t_max = $t_max.")

prog_lock = ReentrantLock()
ndone = Ref(0)
t_start = time()

tasks = Dict{Tuple{Int, Int}, Task}()
for p in eachindex(pairs_), i in 1:samples
  tasks[(p, i)] = Threads.@spawn begin
    out = run_dense(p, i)
    lock(prog_lock) do
      ndone[] += 1
      log_message("run $(ndone[])/$n_runs done: (ε_Y, ε_Z) = $(pairs_[p]), sample $i, \
⟨·⟩(t_max) = $(round(last(out), digits = 6)), $(round(time() - t_start, digits = 1)) s")
    end
    out
  end
end

for (p, (εY, εZ)) in enumerate(pairs_)
  label = ("ε_Y" => εY, "ε_Z" => εZ)
  evs_runs = [fetch(tasks[(p, i)]) for i in 1:samples]

  if eps_mode == :random
    open(eps_output, "a") do io
      println(io, label_header(label, nothing))
      for i in 1:samples
        println(io, i, " ", join(string.(sample_w(i, εY, εZ)), " "))
      end
      print(io, "\n\n")
    end
  end

  save_profile(evs_output, label, evs_runs)
  save_full_samples(evs_full_output, nothing, label, stack_samples(evs_runs))
end
log_message("dense_kim.jl: done → $evs_output")
