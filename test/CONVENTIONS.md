# Convention spec (T2)

**Status: approved by the user on 2026-11-11** (five decisions, listed at the end). Revised the same day after two independent ambiguity reviews; the revision changed wording and added definitions, not conventions (see the change log). **Updated 2026-11-13 (user approval) for the port:** the new frame (§4) and the new converter (§3) are no longer provisional, and the Clifford-angle tolerance of the port is fixed (§2). **Updated 2026-11-16 (user approval) after the T9 review:** invalid-input handling, keyword forwarding and the layer-end disentangler (§2); MPS renormalisation and the scope of the truncated-regime check (§6). **Updated 2026-11-17 (user approval) after Phase 6 deleted the old code:** the old-code items are kept, marked historical, since the saved old data and the T11 comparisons refer to them; QuantumClifford has no `C * PauliOperator` (§4); one entropy function family (§5). **Updated 2026-11-19 (user approval) for PauliPropagation ≥ 0.9:** the key types (§3); and for post-port item 4: the pp seam (§5). **Updated 2026-11-19 (user approval) for post-port item 8:** the layer-end disentangler drops numerical zeros, τ = 1e-10 (§2); this changes `:camps` results against all earlier data. **Updated 2026-11-20 (user approval) for post-port item 9:** doping by a fixed count of triples, the scripts' seeds and output labels (§2); this changes the scripts' samples against all p-based data. **Updated 2026-11-26 (user approval) for the kicked Ising model:** the circuit (periodic boundary conditions), its layer ends, `local_z`, block labels without μ and `Comptime_kim.jl` (§2); a new model, no existing convention changed. **Revised the same day (user approval):** KIM runs stop on a per-method budget (Pauli strings or bond dimension) with a layer cap `t_max`, instead of after a fixed t; new `χmax` keyword for `campssrc_circuit_dynamics` and `mps_circuit_dynamics` (§2). **Updated 2026-12-02 (user approval):** `Comptime_kim.jl` can measure one Pauli string instead of ⟨Z_j⟩ (`observable = :string`, `obs_sites`, `obs_paulis`; default Z_1 Z_{N÷2}) (§2); the `:z` mode is unchanged apart from the parameter line of the output headers. **Same day (user request):** the script is renamed `Dynamics_kim.jl` (§2), with default outdir `output/Dynamics_kim[_string]`. **Updated 2026-12-03 (user approval) for the KIM pairs plan:** the Y kicks get their own deviation ε_Y (`kicked_ising_circuit(εZ, t, N; εY = 0)`), multi-pair block labels, the driver `campssrcpp_circuit_dynamics` (CAMPS-PP whose CAMPS part is `campssrc_circuit_dynamics`), a `deadline` keyword on every driver, and a rewritten `Dynamics_kim.jl`: runs over (ε_Y, ε_Z) pairs, run in parallel and not timed, the `:z` mode and `sites` removed, a parity-sum observable, a per-run wall time (§2). With εY = 0 and no deadline, existing circuits and driver results are unchanged. **Updated 2026-12-04 (user approval) for the hard-cap plan:** a `hardcap` keyword on `campssrc_circuit_dynamics` and `campssrcpp_circuit_dynamics` (default `false`: results unchanged) makes χmax a bound on the bond dimension inside a layer too, and `Dynamics_kim.jl` turns it on by default (`campssrcpp_hardcap = true`), which changes its default `:campssrcpp` outputs (§2). **Same day (user request):** the default `run_walltime` is `7000.0` s instead of `Inf` (§2); `campssrcpp_hardcap` is written in the output headers' parameter line (§2).

Every expected value in the tests comes from this page, the dense reference or the hand-derived golden set, never from the implementation.

**Terms used on this page**
- *Old code*: the pre-port packages (`DisentangleCAMPS`, now the submodule `CampsPP.DisentangleCAMPS`, and `CampsPP`, on the vendored `CliffordMPS`), with the state type `CliffordMPS.CAMPS`. *New code*: the port to MagicTensors.jl (pinned at commit `72eac4b4310042ee714d784e4762121b4f965b68`), with the state type `MagicTensors.QubitCAMPS`. Both stacks lived side by side until Phase 6, which deleted the old code (2026-11-17); it stays recoverable from the `pre-port` tag, and its items below are historical.
- *Dense reference*: `CampsPP/test/DisentangleCAMPS/DenseReference.jl`, an exact state-vector simulator written without reading the implementation.
- *Golden set / assumption pins*: hand-derived checks in `CampsPP/test/DisentangleCAMPS/TestGoldenSet.jl` and `TestEvolve.jl`.
- *PP*: PauliPropagation.jl (≥ 0.9; 0.9.2 when this was written). *QC*: QuantumClifford.jl (0.11.4).
- Symbols: ϕ is always a gate angle in the exp(iϕP) convention; θ is only ever a PP angle; α is the angle of a magic state; |φ⟩ is an arbitrary state.

## 1. Qubits, basis, states

- Qubits are numbered 1…N. Qubit j is MPS site j, position j of a QC string (`P"XYZ"` = X₁Y₂Z₃), and character j of a saved bitstring.
- |0⟩ is the +1 eigenstate of Z, |1⟩ the −1 eigenstate. Paulis are the standard matrices, with Y = iXZ = [[0, −i], [i, 0]].
- `onebitinds` (also called `init_ones`) is the list of qubits in |1⟩. `computationalcamps(N, onebitinds)` is that basis state.
- **Domain-wall ensemble.** `domainwallstate(rng, N, μ)` returns a random basis state and its `onebitinds`. With p = e^μ / (e^μ + e^−μ), each qubit of the left half (1…⌊N/2⌋) is |1⟩ independently with probability 1 − p, and each qubit of the right half with probability p. For μ > 0 the excitations start mostly on the right; μ = 0 gives probability 1/2 everywhere.
- Dense reference: the amplitude of |b₁…b_N⟩ is stored at index 1 + Σⱼ bⱼ 2^(j−1), so qubit 1 is the least significant bit and A₁⊗…⊗A_N is `kron(A_N, …, A_1)`. Comparisons with the code go through Pauli expectation values only, so no memory layout is shared.

## 2. Gates and circuits

- **Rotation.** A gate is a pair (P, ϕ), with P a Hermitian Pauli string (sign ±1), and means U = exp(iϕP) = cos ϕ · 1 + i sin ϕ · P for every real ϕ, sign included.
  - Special values: exp(±iπ/4·P) = (1 ± iP)/√2, exp(±iπ/2·P) = ±iP, exp(i·3π/4·P) = (−1 + iP)/√2, exp(−i·3π/4·P) = −exp(iπ/4·P), and ϕ = 0, π give ±1.
  - exp(iπ/4·P) maps A ↦ iPA for every Pauli A that anticommutes with P. In particular exp(iπ/4·Z) is S† up to a phase, and the phase gate S = diag(1, i) is exp(−iπ/4·Z) up to a phase.
  - **Signed strings.** exp(iϕ(−P)) = exp(−iϕP).
  - **Invalid input.** The new code rejects invalid arguments with `ArgumentError`, the one exception type used for them: a gate string with phase ±i (not Hermitian, so exp(iϕP) is not unitary), in both `apply!` methods and in `rotation_gate`; and a non-finite angle (NaN, ±Inf) in both `apply!` methods.
- **Known bugs in the old `apply!`** (both methods; historical). These were the only `@test_broken` cases, and only on the old type; the new code passes them, and since Phase 6 they are plain tests:
  1. ϕ = −π/4 and ϕ = +3π/4 are wrong in every frame, including the identity frame;
  2. ϕ = ±π/2 is wrong when the frame does not map P to ±P, i.e. when C†PC ≠ ±P (the old code multiplies the frame by P on the wrong side). This can only happen once the frame holds a non-Pauli Clifford, i.e. after a disentangler or a π/4 gate; with a Pauli frame, or whenever C†PC = ±P, the branch is correct.
- **Clifford angles and tolerance.** The physical state must equal exp(iϕP)|ψ⟩ for every real ϕ. Which angles an implementation recognises as Clifford affects only frame-dependent quantities (k, the frame, bond dimensions).
  - The old code recognises |ϕ| ∈ {0, π/4, π/2, 3π/4, π}; other multiples of π/4 (5π/4, 2π, …) take the generic branch. It uses `atol = 1e-6` at 0 and the default `≈` relative tolerance elsewhere.
  - The new code makes this uniform (user, 2026-11-11; defaults decided 2026-11-12): ϕ is taken as Clifford when `isapprox(ϕ, mπ/4; atol, rtol)` holds for the nearest integer m, for every m (any multiple of π/4, of any size, including 0 and ±π). Both `apply!` methods (the four-argument one and the truncating `apply!(ψ, P, ϕ, thl)`) take `atol` and `rtol` as keyword arguments; the defaults are `atol = 1e-10`, `rtol = 0`. `evolve`, `evolve_bonddim` (including their methods taking `pp.PauliString` or `pp.PauliRotation` gates) and `evolve_deepcliffords` take the same keywords with the same defaults and pass them on to `apply!`.
  - Tests use exact Clifford angles, or angles at least 1e-3 away from every multiple of π/4. Angles with 1e-10 < |ϕ − mπ/4| ≲ 1e-8 are avoided in exact-regime tests: the new code takes them as generic, and the MPO apply then loses amplitudes of about 1e-9 (an inherited ITensorMPS precision floor, accepted by the user on 2026-11-12).
- **Circuit order.** `gates[1]` acts on the state first: |ψ_t⟩ = U_t ⋯ U_1 |ψ_0⟩. Angle vectors are in the same order as gate lists.
- **PauliPropagation.** `PauliRotation` with angle θ is exp(−iθP/2). `propagate` takes the gate list and the angle vector in the circuit order above and returns U†OU (checked numerically). A gate (P, ϕ) is passed to PP with θ = −2ϕ. A `PauliRotation` carries no sign, so (−P, ϕ) is passed as (P, θ = +2ϕ).
- **XXZ gate** on a bond (i, i+1): the three commuting gates (XX, ϕ_xy), (YY, ϕ_xy), (ZZ, ϕ_z), stored and applied in that order, all in the exp(iϕP) convention. `xxz_circuit(ϕ_xy, ϕ_z, t, N)` takes the angles in that order.
- **Bricklayer layer:** bonds (1,2), (3,4), … first, then (2,3), (4,5), …, each bond getting its full XX, YY, ZZ triple before the next bond. That is N−1 bonds and 3(N−1) gates per layer for any N (135 at N=46). Layer l ends at gate 3(N−1)·l. For other circuits the caller supplies the layer ends as gate indices.
- **Recording.** The `*_circuit_dynamics` functions return ⟨O⟩ at a list of record points.
  - Record points are the gate indices in `layer_ends`. With `layer_ends = nothing`, every gate is a record point.
  - Entry 1 of the result is the value at t = 0 (before any gate); entry l + 1 is the value after the gate at record point l.
  - PP evaluates the observable, and can stop on `Nmax`, only at record points.
  - `campssrc_circuit_dynamics` and `mps_circuit_dynamics` take a keyword `χmax`. With the default `nothing` they run to the end of the circuit, as before. With an integer χmax they stop after the first record point at which the bond dimension is ≥ χmax, and the value there is still recorded. The bond dimension is the largest link dimension of the MPS (1 for a product state); `campssrc_circuit_dynamics` measures it after the layer-end disentangler. A larger bond dimension between record points doesn't stop a run, unless the hard cap is on (see "Hard cap").
  - `pauliprop_circuit_dynamics` continuing from a CAMPS state after `start_gate` gates returns only the record points after `start_gate`, with no t = 0 entry.
  - **Deadline.** Every driver (`camps_circuit_dynamics`, `campssrc_circuit_dynamics`, `mps_circuit_dynamics`, both `pauliprop_circuit_dynamics` methods, `campspp_circuit_dynamics`, `campssrcpp_circuit_dynamics`) takes a keyword `deadline`. With the default `nothing` it behaves as before. With a real number it stops after the first record point at which `time() ≥ deadline`, and the value there is still recorded. `campssrc_circuit_dynamics` checks it after the layer-end disentangler, where it checks `χmax`. t = 0 is not checked. So with a deadline already past, a driver that starts at t = 0 records t = 0 and record point 1 and then stops, and the PP continuation from a CAMPS state records its first record point after `start_gate` and then stops. `deadline = Inf` never stops a run. Nothing is checked between record points, so a run can overrun the deadline by the work up to its next record point (for PP, one `propagate`). Return values have the same form as without a deadline.
  - **Stop line with a deadline.** A driver writes the reason it writes today (the end of the circuit, or its `Nmax`, `χmax` or `χ`) whenever that reason applies. It writes `(wall time)` only when none applies, i.e. when the run would have continued without the deadline, e.g. `# Pauli prop. stopped at gate 12 (wall time)`. So when a budget and the deadline are both met at the same record point, the line names the budget.
  - **Composed drivers and the deadline.** `campspp_circuit_dynamics` and `campssrcpp_circuit_dynamics` pass `deadline` to both parts. The PP part is not started if `time() ≥ deadline` held at the CAMPS part's last record point after t = 0, whatever reason the CAMPS part's stop line gives. In that case PP adds no value and writes no stop line, s = s_switch, and with `track` the PP lists (`nterms`, `avgweights`, `avgcoeffs`) hold only the hand-over entry, as when the CAMPS part reaches the end of the circuit. Otherwise PP starts as it would without a deadline and checks the deadline at its own record points. The analytical CAMPS part, and campssrc with the hard cap, can stop on χ inside a layer, so they hand over to PP when the deadline had not passed at their last record point, or when they recorded nothing after t = 0.
- **CAMPS-PP with the search disentangler.** `campssrcpp_circuit_dynamics(ψ, χ, camps_thl, thl, Nmax, gates, phases, obs[, output]; criterion = :entangle, strategy = :brickwork, showprogress = false, layer_ends = nothing, track = false, hardcap = false, deadline = nothing)` evolves a copy of ψ with `campssrc_circuit_dynamics(ψ, gates, phases, camps_thl, obs, output; criterion, strategy, layer_ends, χmax = χ, hardcap, deadline)`. It then continues with `pauliprop_circuit_dynamics(ψ_switch, s_switch, gates, phases, thl, Nmax, obs, output; layer_ends, deadline)`, where ψ_switch is the state campssrc returns and s_switch its last gate.
  - So it switches to PP at the first record point after t = 0 at which the bond dimension, measured after the layer-end disentangler, is ≥ χ, and PP starts at gate s_switch + 1. With `hardcap = true` it also switches after a gate inside a layer at which the bond dimension is still ≥ χ after the hard-cap disentangler. PP then starts at the next gate, and its first record point is the end of that layer. `camps_thl` is the SVD threshold of the CAMPS part; `thl` and `Nmax` are PP's.
  - **Values.** campssrc's values (from t = 0), then PP's, with no gap or repeat. Neither part normalises: PP evaluates on ψ_switch as it is, as campssrc evaluates its own values.
  - **Returns** `(evs, s)`, with s the last gate applied. With `track = true` it returns `(evs, s, bonddims, nterms, avgweights, avgcoeffs, s_switch)`: campssrc's bond dimensions (at t = 0 and at each of its record points), PP's lists (the hand-over entry, then one entry per PP record point), and the last gate of the CAMPS part. There is no k, since campssrc counts no magic qubits.
  - If the CAMPS part reaches the end of the circuit, also when χ is reached exactly at the last record point or, with the hard cap, at the last gate, PP adds no value and s_switch = `length(gates)`.
  - Both parts write to `output`. `criterion`, `strategy` and `hardcap` go to campssrc. `layer_ends`, `showprogress` and `deadline` go to both parts.
  - χ is an integer ≥ 1. χ = 1 switches at the first record point after t = 0, or, with the hard cap, after gate 1 unless gate 1 is a record point.
- **Layer-end disentangler** (`campssrc_circuit_dynamics`). At every record point, until the run is flagged as truncated, the CAMPS state is disentangled by sweeps of Clifford gates. The truncation flag is set once norm² < (1 − thl) · norm²(t = 0); from then on the disentangler no longer runs.
  - **Sweeps.** Use the `criterion` (`:chi3` or `:entangle`) and `strategy` (`:snake` or `:brickwork`) passed in. Run at most N sweeps (`max_iter = N`), and stop after the first sweep whose total gain is ≤ `min_diff = 6`.
    - `:snake` covers bonds 1 … N−1, then N−1 … 1. It skips bonds whose dimension is 1 in a snapshot taken at the start of each direction.
    - `:brickwork` covers the odd bonds in order, then the even bonds in reverse.
  - **Numerical zeros.** On a bond, a singular value σ counts as zero when σ ≤ τ·σ_max. Here σ_max is the largest singular value of the same two-site SVD, and **τ = 1e-10** (relative, per value, not ITensors' cumulative `cutoff`). τ is a fixed constant, not a run parameter, and it is not written to output headers. The numerical rank r of a bond is the number of its singular values above τ·σ_max.
  - **Bond search.** On bond (n, n+1), the identity and then each of the 19 gates of `old_entangle_gates()`, in that order, is applied to the state. Each is scored by the singular values across the bond: `:chi3` scores r³, and `:entangle` scores the entropy −Σ p log₂ p over all singular values, with p = σ². The `:entangle` score includes every value the untruncated SVD returns, also those ≤ τ·σ_max; exact zeros add nothing. For a normalised state each value ≤ τ·σ_max adds less than 1e-18 to the score, so leaving them out could change only ties that rounding already decides. Tests don't check this point (user, 2026-11-19). The first gate with the lowest score is applied only if its score is strictly below the identity's. The gain is the identity's score minus that gate's. Without such a gate, the state, its bond dimensions and the frame are unchanged.
  - **Applied gate.** The gate's SVD keeps exactly the singular values above τ·σ_max and drops the rest. In `campssrc_circuit_dynamics` no other truncation applies: no `cutoff`, and no `maxdim` beyond this rule. So a bond that a gate is applied to holds no singular value ≤ τ·σ_max afterwards, and if no bond holds one before a sweep, none does after it. A bond with no applied gate is left as it is, numerical zeros included.
  - **SVD keywords.** `sweep_disentangler(criterion, strategy, max_iter; min_diff, svd_kwargs...)` keeps its ITensors SVD keywords (e.g. `cutoff`, `maxdim`), for truncating uses later in the project. They apply only to the applied gate's SVD, on top of the τ rule; the bond search ignores them. The layer-end disentangler of `campssrc_circuit_dynamics` passes none.
  - **No growth for `:chi3`.** A gate applied under `:chi3` leaves the bond with dimension r_gate < r_identity ≤ the dimension before. `:entangle` gives no such guarantee: lowering the entropy can raise the numerical rank.
  - **Exactness.** The disentangler changes the physical state only by rounding. Each gate is a Clifford compensated in the frame, and only values ≤ τ·σ_max are dropped, a relative weight of at most about 2χ·τ². So it never sets the truncation flag, and campssrc results agree with the exact reference to the exact-regime tolerance (§6).
  - **Historical.** The old code, and the port until item 8, counted every singular value with no tolerance. ITensors keeps exact zeros, so every candidate scored min(2χ_L, 2χ_R)³, the same as the identity, and `:chi3` never applied a gate. `:entangle` gates kept the zero-padded bond, which could grow it. All saved `:camps` data from before item 8 ran with no layer-end disentangling.
  - **The flag is unreliable below thl = 1e-13** (user, 2026-11-16): rounding drift of the norm (about 1e-14) can set it with nothing truncated, so whether and when the disentangler runs then depends on floating-point details, and can differ between the old and new stacks. Behaviour at such thresholds is unspecified and not tested; tests that depend on the disentangler use thl ≥ 1e-11 and check that the norm drift stays far below thl.
- **Hard cap** (`campssrc_circuit_dynamics(...; hardcap = false)`; user, 2026-12-04). With `hardcap = true`, χmax also bounds the bond dimension between record points.
  - After every gate that is not a record point, Clifford or not, and after the truncation flag has been updated for that gate: if the bond dimension is ≥ χmax, the layer-end disentangler above runs once (same criterion and strategy, `max_iter = N`, `min_diff = 6`, the τ rule), unless the run is flagged as truncated. If the bond dimension is then still ≥ χmax, the run stops after this gate. Otherwise it continues, and the check runs again after the next gate that is not a record point.
  - Record points are handled as without the hard cap: the layer-end disentangler runs once, then χmax and the deadline are checked.
  - A stop inside a layer records nothing for that gate: no value and, with `track`, no bond dimension, as in `camps_circuit_dynamics`. The result then has the value at t = 0 and one value per record point before the stop gate. The returned gate index is the stop gate, the returned state is the state after the disentangler at that gate, and the stop line is `# CAMPS (SVD) stopped at gate <i> (bond dim. ≥ <χmax>)`.
  - The deadline is still checked only at record points.
  - **Invalid input.** `hardcap = true` with `χmax = nothing`, and a `hardcap` that is not a `Bool`, raise `ArgumentError`. `hardcap = false` (the default) is exactly the behaviour without the keyword.
  - **Consequences.**
    - With `layer_ends = nothing` every gate is a record point, so `hardcap` changes nothing.
    - Up to the first gate at which the check fires, the run equals the one with `hardcap = false`. So if the bond dimension never reaches χmax between record points (for example χmax > 2^⌊N/2⌋, the largest bond dimension on N qubits), the results are equal.
    - Every state has bond dimension ≥ 1, so with χmax = 1 the run stops after gate 1, unless gate 1 is a record point; then it stops there, as without the hard cap.
    - A run that stopped on χmax returns a state with bond dimension ≥ χmax.
    - The disentangler is exact (above), so values stay exact to the tolerance of §6.
    - Not claimed: that the hard cap never stops later than the same run without it. After the first disentangling inside a layer the two runs differ.
- **Doping.** A mask is a Bool vector over the whole circuit, with T = (N−1)·n_layers entries; entry m refers to the m-th triple in gate order, i.e. gates 3m−2…3m. `xy_magic(phases, mask; magicphase)` replaces the XX and YY angles of every masked triple by `magicphase`; `z_magic` replaces the ZZ angle. `magicphase` is an angle ϕ in the exp(iϕP) convention; it has no fixed value (each script sets it). One call uses one mode for the whole mask.
  - **Count mode** (the scripts' mode since post-port item 9). `doping_mask_count(rng, phases, n)` returns a mask with exactly n `true` entries. n must be a Julia `Integer` with 0 ≤ n ≤ T, and not a `Bool`. Any other n raises `ArgumentError`, including `true`, `false` and floats with an integral value such as `3.0` (the `Bool` rule is not tested). The n triples are drawn uniformly without replacement over the whole circuit, so every set of n distinct triples is equally likely. In particular, each triple is doped with probability n/T, and each pair of triples with probability n(n−1)/(T(T−1)). The mask depends only on the RNG state. The call draws from `rng` itself, not from a copy, and leaves it advanced, so successive calls on one `rng` give independent masks. n counts triples, so in `:xy` mode a mask dopes 2n gates (n XX-YY pairs), and in `:z` mode n gates.
  - **Probability mode** (historical; kept to reproduce p-based runs, in particular the T11 replay of Phase 0). `doping_mask(rng, phases, p)` draws `rand(rng, T)`. Entry m is `true` when the m-th of these T numbers is < p, so the number of doped triples is Binomial(T, p). With `MersenneTwister` (the RNG of the p-based scripts and of the T11 replay) `rand(rng, T)` gives the same numbers as T successive `rand(rng)` calls; with `Xoshiro` it does not (Julia fills longer arrays in bulk), so a p-based mask is reproduced through `rand(rng, T)`, not through scalar draws.
  - **Seeds in the scripts.**
    - `Comptime_prob_tm.jl`: sample i (i = 0 is the warm-up) gets its initial state from seed `rng_seed + i` and its mask from `MersenneTwister(hash((rng_seed + i, n)))`. A sample's mask is the same for every method, and the masks for different n are independent draws, not nested.
    - `TransferredMag_varparams.jl`: the initial state of sample s at the j-th μ comes from a stream seeded by (j, s) only, and its mask from a separate stream seeded by (n, j, s). So a given (μ, sample) has the same initial state for every n; the states at different μ come from independent draws (not from the same draws compared with each μ's domain-wall probability, which would correlate the μ points); and each μ gets its own masks.
  - **Output labels.** Count-mode blocks are headed `# n = <n>, μ = <μ>`, with n written as an integer. Blocks follow the counts in the order given, and both scripts require that list to be strictly increasing (any other list is refused before the run starts). The x column of `comptime_prob_tm.txt` is n, and no equivalent p is written. The T11 replay still writes `# p = <p>, μ = <μ>`.
- **Kicked Ising** (self-dual kicked Ising model near its Clifford point, periodic boundary conditions). On qubit j, ε_Z,j is the deviation of the Z kick from the Clifford point and ε_Y,j that of the Y kick from the self-dual point.
  - **Bonds.** The periodic chain has the bonds of `bricklayer_qinds(N)`, in the bricklayer order above, followed by the wrap bond (1, N), whose qubits are listed as `[1, N]`. The wrap bond exists only for N ≥ 3: at N = 2 it would be (1, 2) again, and N = 1 has no bond. So the number of bonds is B = N for N ≥ 3 and B = N − 1 for N ≤ 2.
  - **Layer.** In order:
    - (ZZ, −π/4) on every bond, in the order above;
    - then (Z_j, ϕ_j^Z) on j = 1, …, N, with ϕ_j^Z = −(π/2 + ε_Z,j)/2;
    - then (Y_j, ϕ_j^Y) on j = 1, …, N, with ϕ_j^Y = −(π/2 + ε_Y,j)/2.

    In PP terms these are rotations by θ = π/2, π/2 + ε_Z,j and π/2 + ε_Y,j. A layer has L = B + 2N gates: 3N for N ≥ 3 (138 at N = 46), 5 at N = 2 and 2 at N = 1. Layer l ends at gate L·l. The ZZ gates commute, so the bond order fixes gate positions only, not the state. The ZZ gates are Clifford. A Z gate is non-Clifford unless ε_Z,j is Clifford under the angle rule above (ε_Z,j = 0, or |ε_Z,j| ≤ 2·atol), and the same holds for the Y gates with ε_Y,j. So the circuit is Clifford when every ε_Z,j and every ε_Y,j is.
  - **Initial state.** The Néel (antiferromagnetic) state |0101…⟩: qubit j is |1⟩ for even j and |0⟩ for odd j, i.e. `onebitinds = 2:2:N`. For odd N, qubits N and 1 are both |0⟩, so the wrap bond is not antiparallel.
  - **Translation invariance.** With the same ε_Z on every qubit and the same ε_Y on every qubit, the layer is invariant under j ↦ j mod N + 1. For even N the Néel state is invariant under j ↦ (j + 1) mod N + 1 (a shift by two), so ⟨Z_j⟩ = ⟨Z_{j+2}⟩ at every layer: one value on the odd qubits and one on the even qubits. For odd N there is no such symmetry.
  - **Builder.** `kicked_ising_circuit(εZ, t, N; εY = 0)` returns `(rotations, phases)` for t layers, with the same layer every time (the deviations don't change between layers) and `Float64` phases in circuit order.
    - εZ and εY are each either a real number, used on every qubit, or a real vector of length N with the value for qubit j at position j. Any other length raises `ArgumentError`; for εY the message names `εY`. The number form equals the vector form with `fill(·, N)`.
    - `εY = 0` gives exactly the circuit of the builder before the keyword existed, since −(π/2 + 0)/2 equals −π/4 in `Float64`. So existing callers are unchanged.
  - **Layer ends.** `kicked_ising_layerends(N, t) = [L·l for l in 1:t]`, with L as above.
  - **Observable.** `local_z(N, j)` is the PP sum with the one term 1.0·Z_j on N qubits.
  - **Labels.** `label_header(label, nothing)` with a single pair writes `# <k> = <v>`, with no μ part; with a μ the header is unchanged. `label_header(labels, nothing)` with a tuple of pairs `(k₁ => v₁, k₂ => v₂, …)` writes `# k₁ = v₁, k₂ = v₂, …`, the items joined by a comma and a space. The `save_*` writers called with `μ = nothing` write these headers. KIM blocks are headed `# ε_Y = <ε_Y>, ε_Z = <ε_Z>`, with the `Float64` values as Julia prints them, e.g. `# ε_Y = 0.0, ε_Z = 0.05`.
  - **`Dynamics_kim.jl`.** The initial state is the Néel state above.
    - **Pairs.** `εYs` and `εZs` are two lists of equal length, converted to `Float64`. They are zipped, not combined into a product: pair p is (εYs[p], εZs[p]), and pairs run in the order given, with no order required.
    - **Runs.** A run is one (pair, method, sample i ≥ 1), numbered r = i within its pair and method. Its circuit is `kicked_ising_circuit(ε_Z, t_max, N; εY = ε_Y)` with the sample's per-qubit deviations. Its values are recorded at t = 0 and at every layer end, until the method reaches its budget, the cap `t_max`, or the run's wall time. A run's stop layer l is its last recorded layer, so runs of one pair can have different lengths across methods and samples.
    - **ε modes.**
      - `eps_mode = :uniform`: ε_Z,j = ε_Z and ε_Y,j = ε_Y on every qubit, and `samples` must be 1.
      - `eps_mode = :random`: sample i at pair (ε_Y, ε_Z) draws w = `2 .* rand(MersenneTwister(hash((rng_seed + i, εY, εZ))), 2N) .- 1`, with u = w[1:N] and v = w[N+1:2N], and uses ε_Z,j = ε_Z·u_j and ε_Y,j = ε_Y·v_j.
      - The w of a (sample, pair) is the same for every method. Draws at different pairs are independent, also for two pairs with the same ε_Z. There is no warm-up sample.
      - `eps_kim.txt` (`:random` only) has one block per pair, with rows `i u_1 … u_N v_1 … v_N` for i ≥ 1. Header: `[sample i, u_1 … u_N (ε_Z,j = ε_Z·u_j), v_1 … v_N (ε_Y,j = ε_Y·v_j); one block per pair]`.
    - **Methods.** `:campssrcpp`, `:campspp`, `:camps`, `:mps` and `:pp`, default `[:campssrcpp, :pp]`.
      - `:campssrcpp` runs `campssrcpp_circuit_dynamics` with:
        - χ = `campssrcpp_χ` (default 16);
        - `camps_thl` = `campssrcpp_camps_thl` (1e-12);
        - criterion `campssrcpp_crit` (`:chi3`) and strategy `campssrcpp_strat` (`:snake`);
        - `thl` = `campssrcpp_thl` (1e-10);
        - `Nmax` = `campssrcpp_Pmax` (100 000);
        - `hardcap` = `campssrcpp_hardcap` (default `true`; user, 2026-12-04). Its value is written in the parameter line of every output header (the first line, `# k1=v1 k2=v2 …` of `initialize_output`) as `campssrcpp_hardcap=true` or `campssrcpp_hardcap=false`, also when `:campssrcpp` is not selected (user, 2026-12-04).
      - The other methods are run as before, each with its own parameters; `:campspp` keeps the analytical CAMPS part.
    - **Stops.** Each method has its own budget. Budgets are checked only at layer ends, and a run stops after the first layer end at which its budget is reached; that layer is still recorded.
      - `:pp` stops once the propagated sum has ≥ `pp_Pmax` Pauli strings.
      - `:campspp` switches to PP at bond dimension `campspp_χ` and then stops once its PP part has ≥ `campspp_Pmax` strings. `:campssrcpp` does the same with `campssrcpp_χ` and `campssrcpp_Pmax`. Neither can stop on its budget before the switch. With `campssrcpp_hardcap = true`, `:campssrcpp` can switch inside a layer, like `:campspp`.
      - `:camps` and `:mps` stop once the bond dimension is ≥ `camps_χmax` or `mps_χmax`.
      - A run that reaches neither its budget nor its wall time stops at layer `t_max`, the cap.
    - **Wall time.** `run_walltime` is in seconds, a `Float64`, default `7000.0` (user, 2026-12-04); `Inf` = no limit. Each run's deadline is `time() + run_walltime`, taken when the run starts executing (not when it is scheduled), and passed to the driver as `deadline` (`nothing` for `Inf`).
    - **Stop layers.** `layers_kim_<method>.txt` has one block per pair, with one row `r l s` per run, where s is:
      - 1 if the budget was reached at layer l, also when l = `t_max` (for `:campspp` and `:campssrcpp`, the PP part recorded layer l with ≥ Pmax strings);
      - otherwise 0 if l = `t_max`;
      - otherwise 2 (stopped on the wall time).

      The header is `[run, stop layer l, s (1 = budget <budget name> reached at l, 0 = stopped on the cap t_max, 2 = stopped on the wall time run_walltime); one block per pair]`. A run stopped on its wall time is kept everywhere: in profiles, resources, `_full` files and `layers_kim.txt`. For each (pair, method) with s = 2 runs, the log has a line giving their number, as it does for the runs stopped on the cap.
    - **Summary.** `layers_kim.txt` has the x columns `ε_Y ε_Z`, then, per method, the mean of l over every run of the pair, its standard error, q1, median, q3, min and max. It has one row per pair finished so far, in pair order.
    - **Observable.** `observable = :string` (default) or `:parities`.
      - With `:string`, the observable is the PP sum with the single term 1.0·P, where P = ∏_k σ_k acts on site s_k.
        - The sites (s_1, s_2, …) are `obs_sites`, default `[1, N ÷ 2 + 1]`, taken in the order given.
        - The Paulis (σ_1, σ_2, …) are `obs_paulis`, each X, Y or Z, default `[:Z, :Z]`. Either it has one entry per site, matched by position, or it has a single entry that applies to every site. For example, `obs_paulis=Y` with `obs_sites` = 1…N gives the global parity ∏_j Y_j, and ⟨Z_j⟩ is `obs_sites=j obs_paulis=Z`.
        - Label of P: the terms `<σ_k><s_k>` in the given order, joined by single spaces, e.g. `Z1 Z24`. Headers write `P = <label>`.
      - With `:parities`, O is the PP sum with the three terms 1.0·X^⊗N, 1.0·Y^⊗N and 1.0·Z^⊗N on all N qubits. `obs_sites` and `obs_paulis` are neither used nor validated. Headers write `O = X_all + Y_all + Z_all`.
      - Below, ⟨·⟩ and `<obs>` stand for ⟨P⟩ and `P = <label>`, or for ⟨O⟩ and `O = X_all + Y_all + Z_all`.
    - **Files.** Every "one block per ε" in a header becomes "one block per pair", and every "one set per ε" becomes "one set per pair".
      - `runs_kim.txt`: header `[run, sample, observable <obs>]`, rows `r i`.
      - The profile `evs_kim_<method>_<exp>.txt` has the header `[layer, mean ⟨·⟩, std. err., over the runs that recorded the layer, <obs>; one block per pair]` and rows `l mean err`.
        - Both statistics are taken over the samples whose run recorded that layer. The mean is NaN when there is no such sample, and the error is NaN when there are fewer than two.
        - Rows go up to the deepest layer that any run of the pair recorded. A late layer is averaged only over the samples that reached it, which favours samples whose cost grows slowly.
      - The full file `evs_kim_<method>_<exp>_full.txt`: header `[layer, ⟨·⟩ (<obs>); one block per run (# sample r), one set per pair]`.
      - Resource files are as before.
        - `:campssrcpp` has bd, NP, PW and PC files. Its NP, PW and PC rows are padded as for `:campspp`, so that row l is layer l: missing before the last layer the CAMPS part recorded, the hand-over entry at that layer, then one entry per PP layer. That layer is the switch layer for a switch at a layer end, and the layer before it for a switch inside a layer. This is what `:campspp` already does.
      - `campssrcpp_switch_kim.txt` (only when `:campssrcpp` is selected):
        - header `[run, switch gate (last gate applied in CAMPS; PP starts at the next one; <n_gates> = never switched), PP stop gate; one block per pair]`;
        - rows `r s_switch s`;
        - s_switch is a layer end, or, with `campssrcpp_hardcap = true`, any gate;
        - after a wall-time stop in the CAMPS part, s_switch = s.

        `campspp_switch_kim.txt` is unchanged apart from "per pair".
      - The default `outdir` is `output/Dynamics_kim` for `:string` and `output/Dynamics_kim_parities` for `:parities`.
    - **Parallel runs, no timings.**
      - All runs of all pairs are scheduled at once on the Julia threads (`-t`). Each run builds its own circuit, state and observable, and its result depends only on its (pair, method, sample) and the parameters. So, when no run stops on its wall time, every output file is byte-identical at any thread count. BLAS and Strided threads stay at `blas_threads`.
      - Files are written in pair order, then method order, then run order. A pair's blocks are written once all its runs have finished, and `layers_kim.txt` is rewritten after each pair.
      - The drivers get `output = nothing`, and there are no per-method log files.
      - The runs are not timed. `comptime_kim.txt`, `gctime_kim.txt` and `comptime_full_kim_<m>.txt` are not written.
      - Progress: one line per finished run, the first line giving the thread count; the format is not fixed.
    - **Cross-check.** The first selected method is compared with each other one on the layers both recorded, with atol 1e-6. A mismatch gives a warning only, and the cross-check is not tested.
    - **Refused** before any output file or directory is written:
      - an unknown, repeated or empty `methods`;
      - an `eps_mode` other than `:uniform` and `:random`, `:uniform` with `samples` ≠ 1, and `samples` < 1;
      - `εYs` or `εZs` empty, of different lengths, or with a pair that appears twice;
      - an `observable` other than `:string` and `:parities` (so `observable=z` is refused);
      - with `:string`: an empty, repeated or out-of-1:N `obs_sites`; an `obs_paulis` entry other than X, Y, Z (upper case; I is refused); an `obs_paulis` whose length is neither 1 nor that of `obs_sites`. So for N = 1 the default `[1, 1]` is refused with `:string`;
      - `pp_thl`, `campspp_thl` or `campssrcpp_thl` ≤ 0 when its method is selected (PP takes the Clifford gates as generic rotations, whose cos(π/2) ≈ 6e-17 branches only a positive threshold removes);
      - `campssrcpp_χ` that is not an integer ≥ 1 when `:campssrcpp` is selected (χ = 1 is allowed: it switches to PP at layer 1, or after gate 1 with the hard cap);
      - `t_max` < 1;
      - `run_walltime` not > 0;
      - a budget (`campspp_Pmax`, `campssrcpp_Pmax`, `pp_Pmax`, `camps_χmax`, `mps_χmax`) that is not an integer ≥ 2 when its method is selected. A Pmax of 1 would stop PP before any gate, and a χmax of 1 would stop every run after layer 1.

      The settings of methods that are not selected are not refused. The removed parameters (`εs`, `sites`) are refused as unknown keys. A `campssrcpp_hardcap` that doesn't parse as a Bool is refused by the parameter parser, like every Bool parameter.
    - **Checkable consequences.**
      - At t = 0, with `:string`: ⟨P⟩ = 0 if any σ_k is X or Y. Otherwise ⟨P⟩ = ∏_k s(s_k), with s(j) = +1 for odd j and −1 for even j (Néel).
      - At t = 0, with `:parities`: ⟨O⟩ = (−1)^⌊N/2⌋, since ⟨X^⊗N⟩ = ⟨Y^⊗N⟩ = 0 on a basis state. For example +1 at N = 4 and N = 16, −1 at N = 6.
      - In the exact regime, ⟨O⟩ equals the sum of the three `:string` runs with `obs_paulis` = X, Y and Z on `obs_sites` = 1…N (same pair and sample), at every layer that all of them recorded.
      - With `:parities` PP starts from 3 strings.
      - With `:string`, listing the (σ_k, s_k) pairs in another order gives the same values. With uniform deviations and even N, shifting every site by 2 (mod N) gives the same values.
      - At (ε_Y, ε_Z) = (0, 0) the circuit is Clifford. PP keeps one string with `:string` and at most 3 with `:parities`. Neither CAMPS-PP switches when its χ ≥ 2 (bond dimension 1 < χ), so without a wall time the runs of `:pp`, `:campspp` and `:campssrcpp` (χ ≥ 2) all reach the cap with s = 0.
      - ε_Y ≠ 0 with ε_Z = 0 is not Clifford, so PP grows.
      - In `:uniform` mode, a run with ε_Y = 0 equals the run of the old circuit at ε = ε_Z. In `:random` mode the draws differ from the old ones (seed and length).

## 3. Pauli strings and sums

- **PauliPropagation integer:** the term equals Σⱼ codeⱼ · 4^(j−1), with codes I=0, X=1, Y=2, Z=3; qubit j occupies bits 2(j−1) (low) and 2(j−1)+1 (high), for every key type.
  - **Key type** (`getinttype`): the smallest of `UInt8`, `UInt16`, `UInt32`, `UInt64`, `UInt128` that holds 2N bits (N ≤ 4, 8, 16, 32, 64); above 64 qubits `NTupleInteger{w}`, with w = ⌈2N/64⌉ 64-bit limbs, little-endian (limb 1 holds bits 0–63), so qubit j lies in limb ⌈j/32⌉. For example N = 10 → `UInt32`, N = 46 → `UInt128`, N = 70 → `NTupleInteger{3}`.
  - Every key type is an `Unsigned` integer with `<<`, `>>`, `&` and `Int(…)` of a value that fits. Tests take the type from the object, not from a literal, except in the pins of this rule. Coefficients are `Float64`.
  - Historical (PP 0.7.3): the key type was the unsigned integer with 8·⌈2N/8⌉ bits (N = 10 → `UInt24`, N = 46 → `UInt96`), the non-native widths created at runtime.
- **QuantumClifford:** (x, z) bits per qubit, X=(1,0), Y=(1,1), Z=(0,1). In terms of the PP bits, z = high and x = low ⊻ high.
- **Phases.** A QC `PauliOperator` with phase byte r stands for iʳ times the Hermitian string, so `P"Y"` is Y itself and a Hermitian operator has r ∈ {0, 2}. "The sign of a string" always means this sign.
- **Old converter** (`cmps.PauliSum(::pp.PauliSum)`; historical, deleted in Phase 6): one term per input term, coefficient unchanged, string with phase byte 0.
- **New converter** (`MagicTensors.QubitPauliSum(::pp.PauliSum)`): one term per input term, the same strings; coefficients converted to `ComplexF64` with zero imaginary part (input coefficients are real or complex). Each key is a `QubitPauli` wrapping a QC `PauliOperator` with phase byte 0, whose (x, z) bits follow the QC rule above, qubit j at position j, for any N (`UInt128` keys at N = 46 and `NTupleInteger` keys above 64 qubits included). No two keys share storage. Tests compare as dictionaries keyed by the length-N string of symbols (character j for qubit j), after dropping terms whose coefficient is exactly 0 on both sides; term order is unspecified.
- **Signed strings in a `QubitPauliSum`.** A term with key ±P and coefficient c stands for c·(±P): the sign of a key counts, wherever it is stored.

## 4. Clifford operators and the CAMPS frame

Throughout this section **C is the state-frame Clifford: |ψ⟩ = C |mps⟩.** All products are operator products.

- **QuantumClifford.** A `CliffordOperator` is defined by its tableau: the images C X_j C† and C Z_j C†. `C"…"` lists the X images first (X₁…X_N), then the Z images. With that definition:
  - `C * Stabilizer` and `apply!(stab, C)` give C P C†. QC has no `C * PauliOperator` (the vendored `CliffordMPS` added one, giving C P C†; it went with the old code in Phase 6). Tests write C P C† for a single string as `cliffconj(C, P)` = `(C * Stabilizer([P]))[1]` (test helper), and the code under test must not rely on `C * PauliOperator`;
  - `inv(C)` is the operator C† (= C⁻¹), so `cliffconj(inv(C), P)` and `apply!(stab, inv(C))` give C† P C;
  - `A * B` is the operator product A·B, so B acts first.

  Each of these is pinned by a direct hand-derived test (assumption pins). The pins show that the functions agree with the tableaus. That a tableau row means C X_j C† for the actual matrices of §1 (hence `tPhase` = diag(1, i), X → Y) is checked only by the dense reference, through physical expectation values.
- **`DisentangleCAMPS.apply(P, C)`** returns C†PC (the Heisenberg image).
- **Old frame** (historical). `CAMPS` stored `Cdag` = C⁻¹, so |ψ⟩ = Cdag⁻¹ |mps⟩ and ⟨ψ|P|ψ⟩ = ⟨mps| Cdag P Cdag⁻¹ |mps⟩. The old `paulinature` and `disentangler` took the state-frame C, i.e. `inv(ψ.Cdag)`, as their Clifford argument.
- **New frame** (checked against the pinned commit). `QubitCAMPS` holds |ψ⟩ = C |mps⟩. It stores either C (`daggered = false`) or C† (`daggered = true`, upstream's lazy flag); `get_clifford(ψ; daggered = d)` returns C for d = false and C† for d = true, whichever is stored. Tableau assertions are on the logical C (or C†), whatever the flag, and tests build non-trivial frames in both storages.
- **Frame update rules.** The state-frame column holds for `QubitCAMPS` (and held for the old stack); the old storage column (historical) is the same rule written for `Cdag`.

  | Operation on the state | State frame | Old storage |
  |---|---|---|
  | Clifford gate G | C ← G·C | Cdag ← Cdag·G⁻¹ |
  | Disentangled rotation, with (D, s) | C ← C·D, then exp(i·sϕ·X_{k+1}) on the MPS | Cdag ← D⁻¹·Cdag, then the same |
  | `:logical` rotation | C unchanged; exp(iϕ·C†PC) on the MPS | Cdag unchanged; the same |
  | `:trivial` rotation | nothing | nothing |
- **Frame-invariant tests** assert only on the physical state, through Pauli expectation values (and the stabilizer Rényi entropy, §5). **Frame-dependent tests** assert on `Cdag`/C, the MPS alone, k, or bond dimensions; they are tagged, and run on each stack with that stack's own rules (e.g. which angles are Clifford, §2). Since Phase 6 the only stack is `QubitCAMPS`.
- **Magic qubits.** With k magic qubits the MPS is |M⟩ = |m⟩₁…ₖ ⊗ |0⟩^(N−k), where |m⟩ is an arbitrary k-qubit state, in general entangled. k = 0 means |0…0⟩; k = N means no constraint.
  - k is tracked by the caller and returned by `apply!(ψ, k, P, ϕ)`. It increases by 1 only for a `:disentanglable` gate at an angle not recognised as Clifford; Clifford-angle gates go into the frame and leave k unchanged.
  - `addmagicstate!(ψ, k, α)`, with k the count before the call, multiplies qubit k+1 of the MPS by cos α · 1 + i sin α · X, i.e. turns its |0⟩ into exp(iαX)|0⟩. It does not change any counter. For a gate (P, ϕ) with disentangler sign s, α = s·ϕ.
- **`paulinature(k, C, P)`**, for Q = C†PC, ignoring the sign of Q: `:disentanglable` if Q has X or Y on a qubit > k; otherwise `:trivial` if Q is the identity on qubits 1…k; otherwise `:logical`. So at k = 0 every non-disentanglable Q is `:trivial`, and at k = N nothing is `:disentanglable`.
- **Disentangler.** `disentangler(k, C, P)` is tested at two levels. Let Q = C†PC have an X or Y on some qubit > k, and let s = ±1 be the sign of Q (§3). Its behaviour for any other Q is undefined; callers check `paulinature` first.
  - **Correctness properties** (frame-invariant; held on the old code and must hold on the new, on seeded random (k, C, P)). The returned (D, s) satisfy:
    1. D†QD = s · X_{k+1};
    2. D fixes every state |φ⟩₁…ₖ ⊗ |0…0⟩, up to one global phase. In tableau form, with G the group generated by Z_{k+1}, …, Z_N with sign +: D Z_j D† ∈ G for j > k, and D A D† ∈ A·G for A = X_j, Z_j with j ≤ k. (Requiring D A D† = A exactly is too strong: the pinned D fails it.)

    Then exp(iϕP)·C|M⟩ = (CD)·exp(i·sϕ·X_{k+1})|M⟩. Any D with these properties gives the right state.
  - **Pinned construction** (tagged implementation-specific). The properties leave D free, and the choice of D sets the frame, and with it later bond dimensions and the layer at which CAMPS-PP switches to PP. The construction is deterministic, so it is specified here and the tests pin the exact D:
    1. i = the smallest index > k where Q has X or Y.
    2. If Q_i = Y: D₁ = S_i, the phase gate diag(1, i) on qubit i (S†YS = X). Otherwise D₁ = 1.
    3. If i ≠ k+1: D₂ = SWAP(i, k+1). Otherwise D₂ = 1.
    4. Let Q′ = (D₁D₂)† Q (D₁D₂), which has X on qubit k+1 and the same sign as Q. D₃ = the product, over all j ≠ k+1 (both j ≤ k and j > k+1) where Q′ is not the identity, of controlled-σ_j = |0⟩⟨0|_{k+1} ⊗ 1 + |1⟩⟨1|_{k+1} ⊗ σ_j, with σ_j ∈ {X, Y, Z} the unsigned Pauli of Q′ on qubit j (CNOT, CY, CZ; control k+1, target j). These commute.
    5. D = D₁ D₂ D₃, so D₃ acts first on a state.

    Expected tableaus are worked out by hand from steps 1–5 and must also pass properties 1–2. `build_D`, `swapqubits` and `reducetoX` are pinned only through the full D; the intermediate sign returned by `reducetoX` is bookkeeping and not part of the spec.
  - **Port.** If the reimplementation keeps this construction, the pins carry over unchanged. If it uses the upstream choice of D, the pins are rewritten deliberately and the resource changes are reviewed in the old-vs-new comparison.

## 5. Observables and entropies

- **`expectation(ψ, O)`** returns ⟨ψ|O|ψ⟩ for the physical state |ψ⟩ = C|mps⟩, i.e. ⟨mps|C†OC|mps⟩, not divided by ⟨mps|mps⟩. O is a signed Pauli string or a Pauli sum. Tests compare the real part and require |imaginary part| ≤ 1e-10.
- **The pp seam** `expectation(ψ::QubitCAMPS, O::pp.PauliSum; method = :perterm, normalized = false, verbose = false)` (post-port item 4; decided by the user 2026-11-19).
  - It returns Σ c_P ⟨mps|C†PC|mps⟩ over the terms (P, c_P) of O, i.e. ⟨ψ|O|ψ⟩ as above, as a `ComplexF64`. With `normalized = true` it returns that value divided by ⟨mps|mps⟩ (= ⟨ψ|ψ⟩). The default is `false`.
  - Coefficients may be real or complex. With complex coefficients the value is complex, and tests compare the whole complex number. The identity term contributes c·⟨mps|mps⟩. An empty sum gives 0.
  - `method = :perterm` (the default) evaluates the sum term by term. `method = :mpo` is the earlier route (conjugate → OpSum → MPO → `inner`), kept for checks. The two agree to 1e-12 on the tested sums (the exact-regime cases and the T8 hand-off sums). Any other `method` raises `ArgumentError`.
  - *Cost of `method = :perterm`.* Cut each conjugated string C†PC after its last non-identity site. The evaluation builds the left environment of each distinct non-empty prefix of the cut strings exactly once (the nodes of their prefix tree), and none for the identity term.
  - It accepts an MPS in any gauge (any orthogonality centre, or none) and either frame storage (§4).
  - ψ is unchanged: after the call, the MPS tensors (with their site and link indices) and the stored frame, `daggered` flag included, are bitwise equal to what they were before.
  - It runs serially, with no threads inside one call, so repeated calls on the same input return bitwise-equal values.
  - `verbose = true` prints progress and returns the same value.
- **Transferred magnetization.** `transferredmagnetization(N, init_ones)`, with L = {1, …, ⌊N/2⌋}, R = the other qubits, n₁ᴸ(0) = |init_ones ∩ L| and n₀ᴿ(0) = |R ∖ init_ones|, returns the `pp.PauliSum`

  O = −½ Σ_{j∈L} Z_j + ½ Σ_{j∈R} Z_j + (N/2 − n₁ᴸ(0) − n₀ᴿ(0)) · 1.

  - This is (ones gained by L) + (zeros gained by R), and ⟨O⟩ = 0 on the initial state. The identity term is always present, also when its coefficient is 0.
  - For a circuit that conserves ΣZ, ⟨O⟩ = 2 × (net number of 1s moved from R to L): one excitation crossing right → left gives +2, left → right gives −2. A single flip that breaks the conservation gives ±1.
  - The factor 2 is intended (user, 2026-11-11): it is the mathematical definition in Rosenberg et al.
- **Entanglement entropy:** von Neumann, log base 2: S = −Σ p log₂ p over the squared Schmidt values p of a bond, with 0·log 0 = 0. It is defined for a normalised state (Σp = 1); the functions do not normalise, and tests use normalised states. `entanglement_entropy` returns N−1 values, element b for the bond between sites b and b+1. On a CAMPS it is the entropy of the MPS part, which depends on the frame, so it is a frame-dependent quantity. The code has no function for the entropy of the physical state.
- **Stabilizer Rényi entropy:** for a normalised state, with Ξ_P = ⟨P⟩²/2ᴺ over all 4ᴺ unsigned strings (ΣΞ = 1): M_α = (1−α)⁻¹ log₂ Σ_P Ξ_Pᵅ − N; α = 1 is −Σ Ξ log₂ Ξ − N; the linear entropy is 1 − 2ᴺ Σ Ξ². Not divided by N (scripts do that themselves). M_α = 0 for stabilizer states; the single-qubit state exp(iπ/8·X)|0⟩ has M₂ = log₂(4/3). It is invariant under Cliffords, so the value for the MPS part equals that of the physical state, and it is frame-invariant.
- **Entropy functions:** MagicTensors' `stabilizer_entropy` (exact, and sampled with a sample count) and `entanglement_entropy`, tested against these definitions; both take a plain MPS. The old `sEntropy`/`eEntropys!` (CliffordMPS) followed the same definitions and were tested the same way until Phase 6.

## 6. Tolerances

All tolerances are absolute.

- **Exact regime** (no truncation): 1e-10 on each expectation value, whether of a single string or of a sum; 1e-10 on entropies.
- **Old vs new,** on replayed circuits. A *sample* is one circuit realisation (initial bitstring plus doping mask); the quantity is ⟨O⟩ at the end of each layer.
  - CAMPS-PP layers that come before the switch to PP in both the old and the new run: |Δ⟨O⟩| ≤ 1e-10.
  - Every other layer and method: |Δ⟨O⟩| ≤ δ = 1e-6, per sample and per layer. A sample above δ is investigated individually; δ is not loosened without the user's written approval.
- **Norm drift in the truncating CAMPS method.** `apply!(ψ, P, ϕ, thl)` sends every non-Clifford gate through an SVD and never renormalises, and `expectation` is not normalised (§5), so ⟨O⟩ carries the rounding drift of the norm (measured: norm² off by 4e-12 after 310 gates at N = 46, i.e. 1.3e-10 on ⟨O⟩ ≈ 30). For this method, over long circuits, tests require |norm² − 1| ≤ 1e-10 and compare ⟨O⟩ up to that drift, or after dividing by norm².
- **Renormalisation in `mps_circuit_dynamics`.** Unlike the truncating CAMPS method, it truncates after every gate at `cutoff = thl` and then renormalises, as the old code did, so the state it returns has norm 1 and the ⟨O⟩ it records are those of a normalised state. Tests require |norm − 1| ≤ 1e-12 on the returned state.
- **Truncated regime.** No absolute error bound is specified. Tests require only that the error vanishes without truncation and, on the configuration tested, that it does not grow as the threshold is tightened. The latter is not a general property of the methods (for the MPS method, one small configuration gives an error of 0.016 at thl = 0.1 and 0.028 at thl = 0.03), so a threshold-ladder test uses a configuration where it has been checked to hold.
- Per-method parameters stay separate (χ_camps, thl_pp, Nmax_pp).

## Decisions (all approved by the user, 2026-11-11)

1. **Rotation convention** (§2): exp(iϕP) for all signed ϕ. Catching Clifford angles in dedicated branches is fine and stays; only the two bug classes listed in §2 are wrong. The branches for 0, π, +π/4 and −3π/4 agree with the convention.
2. **Transferred magnetization** (§5): the operator with the factor 2 is the intended one; only the docstring is wrong.
3. **Entropy normalisation** (§5): log base 2 for both entropies, M_α as written, no division by N inside the functions.
4. **Disentangler** (§4): properties 1–2 plus the pinned construction, with the swap in step 3.
5. **New frame** (§4): provisional until the upstream commit is pinned. **Resolved 2026-11-13:** checked against the pinned commit and no longer provisional.

## Change log

- 2026-11-11: drafted; decisions 1–5 approved.
- 2026-11-11: older tests that expected CPC† from `apply(P, C)`, and one that expected a disentangler without the swap, were stale and have been replaced.
- 2026-11-11: revised after two independent reviews (one as a test author, one as the port implementer; each read only this page). Added: the terms list and one symbol per meaning; the state-frame definition of C and the frame update table; the exact scope of the two bug classes; mask indexing and `magicphase`; the PP key-type rule and the handling of signed gates; the tableau form of property 2; the definition of controlled-σ_j and of the sign s; magic-qubit bookkeeping; `expectation` on the physical state; the transferred-magnetization formula with ⌊N/2⌋ and the identity term; entropy normalisation and bond order; absolute tolerances and the definition of a sample. Removed "full-state entropies" from the frame-invariant list (the code has no such function).
- 2026-11-11: after the adversarial test review, bug class 2 in §2 was narrowed from "the frame is not a Pauli operator" to "C†PC ≠ ±P" (the reviewer showed a non-Pauli frame where ±π/2 is correct).
- 2026-11-11: added, with the user's approval: the recording conventions (§2).
- 2026-11-11: added, with the user's approval: the domain-wall ensemble and its orientation (§1); the norm-drift allowance for the truncating CAMPS method and the absence of a bound for the truncated regime (§6).
- 2026-11-13, with the user's approval: updated for the port. §2: the old-type-only scope of the known bugs; the new code's Clifford-angle rule and its defaults (atol 1e-10, rtol 0, every multiple of π/4; decided 2026-11-12); angles to avoid because of the ~1e-9 MPO precision floor. §3: the new converter's key layout, no longer provisional; signed keys. §4: the new frame, checked against the pinned commit, with both storages; frame-dependent tests run per stack. §5: the two entropy function families. Terms: the pinned MagicTensors commit; QuantumClifford is 0.11.4 (the Manifest version), not 0.11.3. No convention changed.
- 2026-11-16, with the user's approval, after the T9 review: §2: invalid input (±i strings, non-finite angles) rejected with `ArgumentError`; the `atol`/`rtol` keywords also cover the truncating `apply!` and are passed on by `evolve`, `evolve_bonddim` and `evolve_deepcliffords`; the layer-end disentangler of `campssrc_circuit_dynamics` (old-code parameters) and its truncation flag, unreliable below thl = 1e-13. §6: `mps_circuit_dynamics` renormalises; the truncated-regime monotonicity holds per tested configuration, not in general. No convention changed.
- 2026-11-17, with the user's approval, after Phase 6 deleted the old code: old-code items marked historical (terms, §2 known bugs, §3 old converter, §4 old frame and old storage column, §5 old entropy functions); §4: QC has no `C * PauliOperator` (it was the vendored CliffordMPS's), tests use the helper `cliffconj`; §5: `entanglement_entropy` named for the bond order. No convention changed.
- 2026-11-19, with the user's approval: PP ≥ 0.9 key types (§3, Terms). The bit layout is unchanged; no convention changed.
- 2026-11-19, with the user's approval: §5, the pp seam for post-port item 4 (per-term evaluation; the MPO route kept as `method = :mpo`; the `normalized` keyword; ψ unchanged; serial). Values are unchanged up to rounding; no convention changed.
- 2026-11-19, with the user's approval: §5, the cost of `method = :perterm` (each prefix environment built exactly once), because the CAMPS-PP speed-up is a result of the investigation. It replaces the sentence saying that term order and environment reuse are not part of the spec. No value changed.
- 2026-11-19, with the user's approval: §2, the layer-end disentangler for post-port item 8: numerical zeros (σ ≤ τ·σ_max, τ = 1e-10, measured in `scripts/item8/`), used both by the search and by the applied gate; `:chi3` = (numerical rank)³; no growth for `:chi3`. **This changes a convention:** `:camps` results, bond dimensions and timings differ from all data saved before item 8.
- 2026-11-20, with the user's approval, after the item 8 fresh-context review: §2, the `:entangle` search scores the values ≤ τ·σ_max too; their contribution is below 1e-18 each, and this point is not tested. Describes the code as it is; no value changed.
- 2026-11-20, with the user's approval: §2, doping for post-port item 9: the count mode (`doping_mask_count`, n distinct triples uniform without replacement over the whole circuit, `ArgumentError` outside 0 ≤ n ≤ T); the probability mode kept as historical, for the T11 replay; the scripts' seeds (`Comptime_prob_tm.jl` masks from `hash((rng_seed + i, n))`; `TransferredMag_varparams.jl` initial states from (μ index, sample) only, masks from a separate stream on (n, μ index, sample)); the `# n = …, μ = …` labels. **This changes a convention:** new runs can't be compared sample by sample with any p-based data, and `TransferredMag_varparams.jl` initial states differ from old runs.
- 2026-11-20, with the user's approval, after the item 9 mutants: §2, a `Bool` is not a valid count (Julia counts `Bool` as an integer, which the earlier wording allowed). Describes the code as it is; not tested; no value changed.
- 2026-11-20, at the user's request, after the item 9 fresh-context review: §2 doping. (1) The count is a Julia `Integer`: integral floats such as `3.0` are refused (the code already did; not tested). (2) `doping_mask_count` advances `rng`, so successive calls give independent masks (the code already did; not tested yet). (3) "Each triple is then doped" reworded ("In particular"), since it read as a second sampling step. (4) The probability mode is defined through `rand(rng, T)`; "one `rand(rng)` per triple" held for `MersenneTwister` only, not for `Xoshiro`. (5) `TransferredMag_varparams.jl`: the states at different μ come from independent draws (the code already keyed the state stream on the μ index). (6) The count list must be strictly increasing in both scripts (new check in the scripts, so the blocks and the plots follow increasing n). No value changed.
- 2026-11-20, with the user's approval, after the item 9 review test follow-ups: §2 doping. The type rule (non-`Int` integers accepted, `3.0` and `3//1` refused) and the refusal of count lists that are not strictly increasing are now tested; only the `Bool` rule stays untested. Wording only; no value changed.
- 2026-11-26, with the user's approval: §2, the kicked Ising model with periodic boundary conditions (`kicked_ising_circuit` with uniform or per-site ε, the wrap bond (1, N) for N ≥ 3, `kicked_ising_layerends`, `local_z`, the Néel state |0101…⟩), `label_header(label, nothing)`, and `Comptime_kim.jl` (per-site runs from the Néel state, the `:random` ε draws, independent per (sample, ε), run numbering, `# ε = …` blocks, refusals). New items only; no existing convention or value changed.
- 2026-11-26, with the user's approval: §2, KIM runs stop on a budget instead of after a fixed t. Pauli strings for PP and CAMPS-PP (`pp_Pmax`, `campspp_Pmax`) and bond dimension for CAMPS and MPS (`camps_χmax`, `mps_χmax`), checked at layer ends, with a layer cap `t_max`. Adds the stop-layer files `layers_kim_<method>.txt` and `layers_kim.txt`, timing statistics over every run, profiles over the samples that reached each layer, and the new refusals. Recording: a new `χmax` keyword for `campssrc_circuit_dynamics` and `mps_circuit_dynamics`, whose default `nothing` keeps the current behaviour. No existing value changed.
- 2026-12-02, with the user's approval: §2, `Comptime_kim.jl` gets an observable switch. `observable = :string` runs one Pauli string P per sample (`obs_sites`, default `[1, N ÷ 2]`; `obs_paulis`, default `[:Z, :Z]`, one per site or one for all), with its label, file headers, default `outdir` `output/Comptime_kim_string`, refusals and checkable consequences. It answers the finding that at N = 46 ⟨Z_j⟩ is exactly 0 for 1 ≤ t ≤ N/2 (Néel is a solvable state of the dual-unitary circuit), beyond the reach of the default budgets. `:z` stays the default; its values and headers are unchanged except that the parameter line lists the three new parameters.
- 2026-12-02, at the user's request: §2, `Comptime_kim.jl` renamed `Dynamics_kim.jl`, since its target is the dynamics, not the timing; default `outdir` now `output/Dynamics_kim` (`output/Dynamics_kim_string` for `:string`). The file names inside `outdir` (including the timing files `comptime_kim.txt`, `gctime_kim.txt`, `comptime_full_kim_<m>.txt`) are unchanged. Earlier entries keep the old name. No value changed.
- 2026-12-03, with the user's approval: §2, for the KIM pairs plan. The circuit:
  - Y kicks at θ = π/2 + ε_Y (`εY` keyword of `kicked_ising_circuit`, default 0, which gives the earlier circuit exactly).

  The drivers:
  - multi-pair `label_header`;
  - `campssrcpp_circuit_dynamics` (campssrc with `χmax = χ`, then PP from its state at the layer end where it stopped);
  - a `deadline` keyword on every driver (checked at record points after t = 0; a budget's stop line takes precedence; composed drivers don't start PP after the deadline).

  `Dynamics_kim.jl`:
  - runs over zipped (ε_Y, ε_Z) pairs, with independent u and v in `:random` mode (new seed, 2N draws, no warm-up);
  - the `:z` mode and `sites` removed; `:string` is the default, and its default outdir is now `output/Dynamics_kim`;
  - a new `:parities` observable;
  - the `:campssrcpp` method (`campssrcpp_χ` an integer ≥ 1), and default methods `[:campssrcpp, :pp]`;
  - runs in parallel on the Julia threads, with no timing files and no log files;
  - a per-run `run_walltime`, with s = 2 in `layers_kim_<m>.txt`;
  - the spec's default `obs_sites` corrected to `[1, N ÷ 2 + 1]`, as in the code since `bd82531`.

  **This changes conventions of the script:** its outputs can't be compared file by file with earlier runs (no `:z` mode, new block headers and x columns, new random draws). The library's earlier results are unchanged.
- 2026-12-04, with the user's approval: §2, for the hard-cap plan. `hardcap` keyword on `campssrc_circuit_dynamics` and `campssrcpp_circuit_dynamics` (default `false`, results unchanged). With `true`, χmax also bounds the bond dimension inside a layer: disentangle once, and stop at the gate if it is still ≥ χmax. `Dynamics_kim.jl` gets `campssrcpp_hardcap`, default `true`; the padding wording for a switch inside a layer is made explicit (as `:campspp` already did). **This changes the script's default `:campssrcpp` outputs** (switch gates and padding rows). The drivers' defaults are unchanged.
- 2026-12-04, at the user's request: §2, `Dynamics_kim.jl`'s default `run_walltime` is `7000.0` s (a `Float64`, so the typed parameter parser accepts values such as `1e-9`), instead of `Inf`. Set by the user in `e589d48` as the `Int` `7000`; the spec followed. Default runs that take longer than 7000 s now stop on the wall time (s = 2).
- 2026-12-04, at the user's request: §2, `Dynamics_kim.jl` writes `campssrcpp_hardcap=<true|false>` in the parameter line of every output header, also when `:campssrcpp` is not selected (the code already did; the plan's step 1 asked for it, and the first hard-cap wording left it out).
- Open follow-ups outside this page: none. (Done: the `transferredmagnetization` docstring, Phase 2; the key layout, the new-frame check and the Clifford-angle defaults, 2026-11-13.)
