# Joining CAMPS and Pauli propagation

Simulations of Clifford-augmented MPS (CAMPS) joined with Pauli propagation (PP), the
"sandwich" CAMPS-PP method: a circuit is evolved with CAMPS until the bond dimension reaches
a threshold, and the rest of the circuit is handled by propagating the observable with PP.
Built on [MagicTensors.jl](https://github.com/MagicTensors/MagicTensors.jl),
[PauliPropagation.jl](https://github.com/SparqleSim/PauliPropagation.jl) and
[QuantumClifford.jl](https://github.com/QuantumSavory/QuantumClifford.jl).

## Layout

| Path | What it is |
|---|---|
| `CampsPP/` | The package: CAMPS evolution and disentangling (submodule `DisentangleCAMPS`), the PauliPropagation ↔ MagicTensors bridge, circuit builders, the `*_circuit_dynamics` drivers, output writers and plain-text progress logging. Self-contained, with its own `Project.toml`/`Manifest.toml`, so it can be shared on its own. |
| `*.jl` (root) | Simulation scripts, see below. |
| `scripts/ScriptSetup.jl` | Shared script setup: `@parameters` (command-line overrides), `param_header`, `setup_threads`. |
| `plotting/` | gnuplot (and one Julia) plot scripts, run from the repo root. Each reads the newest fetched run's copy of the folder its script writes, `output/runs/<run id>/files/output/<Script>/` (`output/<Script>/` itself if no run was fetched), and writes its plots to `output/plots/<run id>/`; `gnuplot -e "run='<run id>'" plotting/<file>.plt` plots an older run (selection logic in `run_dirs.sh`). `plotting/plot_prob_tm_all.sh [run id]` runs all the `Comptime_prob_tm` plots on the newest fetched run (or the one given). `gnuplot -c plotting/plot_comptime_diff.plt [quantity=diff|ratio] [other=pp|camps] [xaxis=n|frac] [ymin=… ymax=…] [run id …]` plots the mean-time difference t_PP − t_CAMPS-PP (or the ratio t_PP / t_CAMPS-PP on a log scale; PP → CAMPS with other=camps) of several `Comptime_prob_tm` runs on one plot. The old data under `output/old/carlos_*` are plotted with `gnuplot -e "dir='output/old/…'" plotting/<file>.plt`, as each file's header says, into `output/plots/carlos_*/`. |
| `scripts/remote/` | Running scripts on the remote machine and fetching the results (`run.sh`, `fetch.sh`; see its README). |
| `test/` | `runtests.jl` (runs the CampsPP suite) and `CONVENTIONS.md` (the conventions the tests pin). |
| `output/` | All results (not tracked by git). |

## Setup

Developed with Julia 1.13.3. From the repository root:

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

The root environment loads `CampsPP` from the local folder and pins MagicTensors to a
commit (see `[sources]` in `Project.toml`).

## Running a script

```bash
julia --project=. -t 4 Comptime_prob_tm.jl methods=campspp,pp magic_counts=0,20 samples=10
```

- **Parameters.** Every value in a script's `@parameters` block can be overridden as
  `key=value`. Values are parsed to the type of the default: numbers (also `pi/4`-style
  expressions; integers also as `1e7`), `true`/`false`, symbols without the colon
  (`camps_crit=entangle`), strings, comma-separated
  lists without spaces (`Ns=12,24`) and ranges (`fractions=0.1:0.1:1.1`). An unknown key is
  an error. `julia --project=. <script>.jl help` lists the parameters and their values.
- **Output.** Each script writes to `output/<script name>/` (override with `outdir=…`). The
  data files written with `initialize_output` start with a `# key=value …` header that
  records all the parameters. Exceptions: `Randrot_complexity.jl`'s `gen_results.dat` has its
  own header (`rng_seed`, `n_samples`, then one block per N), and the per-method
  `comptime_N<N>_<method>_log.txt` trajectories of `Comptime_prob_tm.jl` have none.
- **Progress.** Plain timestamped lines on stdout (no progress bars), so a log redirected
  to a file can be followed with `tail -f`.
- **Threads.** Every script gives BLAS and Strided 1 thread: at these sizes more only costs
  time (plan item 7's thread test, 2026-11-20: `-t 8` was 1.5–1.8× slower than `-t 1`).
  `Comptime_prob_tm.jl`, `TransferredMag_varparams.jl` and `Dynamics_kim.jl` take a
  `blas_threads=…` override (recorded in the output headers; Strided is capped at `-t`).
  `TransferredMag_varparams.jl` runs samples in parallel, and `Dynamics_kim.jl` runs, one per
  Julia thread (`-t`); `Comptime_prob_tm.jl` runs them one after another, so that its
  per-sample times aren't contended, and needs no more than `-t 1`. On carlos use at most 20
  threads, and always pass `-t` to `scripts/remote/run.sh` (`-t auto` would take 192).

| Script | Computes |
|---|---|
| `Comptime_prob_tm.jl` | Transferred magnetization in doped XXZ Floquet circuits (N = 46): computation time, resources (bond dimension, number and weight of Paulis), expectation values and switch points vs the number of doped gate triples per sample (exactly n, placed uniformly at random), for CAMPS-PP, CAMPS, MPS and PP. |
| `Weight_xxz.jl` | PP weight truncation in doped Floquet XXZ circuits (transferred magnetization; circuits and draws as `Comptime_prob_tm.jl`): per doping count, sample and method (`:campspp`, `:campssrcpp`, `:pp`), one run per cap w in `max_weights`, whose PP part drops every Pauli string with more than w non-identity sites (keyword `max_weight` of the PP drivers; w = N is no cap, run only if given). Runs one after another, highest cap first, and timed; expectation-value error as a convergence estimate against the same method's run at the highest cap in `max_weights` (`reference=maxweight`, the default; NaN for that run) or against an exact dense statevector (`reference=dense`, N ≤ 24). Writes per-run rows (`runs_weight_xxz_<m>.txt`), per-cap means (`weight_xxz_<m>.txt`) and per-layer values and errors (`evs_weight_xxz_<m>.txt`) into `output/Weight_xxz`. |
| `Dynamics_kim.jl` | ⟨O⟩ in the self-dual kicked Ising model near its Clifford point (periodic chain, Néel initial state) over (ε_Y, ε_Z) pairs (`εYs`, `εZs`, zipped): deviations of the Y kicks from the self-dual point and of the Z kicks from the Clifford point, uniform or per-site random. Stop layers, resources, expectation-value profiles and switch points per pair, for CAMPS-PP with the search disentangler (`:campssrcpp`; with `campssrcpp_hardcap = true`, the default, `campssrcpp_χ` also caps the bond dimension inside a layer, so it can switch to PP mid-layer), CAMPS-PP, CAMPS, MPS and PP. `:campssrcpp` and `:camps` (whose CAMPS part truncates at `campssrcpp_camps_thl`, `camps_thl`) record ⟨ψ|O|ψ⟩/⟨ψ|ψ⟩ without renormalising the state, and write its discarded weight 1 − ‖ψ‖²/‖ψ(0)‖² as `resources_kim_DW_*` files. O is X^⊗N + Y^⊗N + Z^⊗N by default (`observable=parities`, into `output/Dynamics_kim_parities`), or, with `observable=string`, one Pauli string (`obs_paulis`, `obs_sites`; default Z_1 Z_{N/2+1}, e.g. `obs_paulis=Y` on every site for the global parity; into `output/Dynamics_kim`). Each run (pair, method, sample) goes until its method's budget (`campssrcpp_Pmax`, `campspp_Pmax`, `camps_χmax`, `mps_χmax`, `pp_Pmax`), the cap `t_max` (default 2N) or its wall time `run_walltime`. Runs go in parallel, one per Julia thread (`-t`), and are not timed; outputs don't depend on the thread count unless a run hits its wall time. See test/CONVENTIONS.md §2 "Kicked Ising". |
| `dense_kim.jl` | Exact dense reference for `Dynamics_kim.jl`: ⟨O⟩ at t = 0 and after every layer 1 … `t_max` on a full state vector, for the same pairs, observables (`observable`, `obs_paulis`, `obs_sites`) and `:uniform`/`:random` draws. Each layer is a diagonal ZZ + Z phase and the Y kicks through two in-place fast Walsh–Hadamard transforms, O(N 2^N) per layer; memory 3 · 16 · 2^N bytes per run (N = 24: 0.8 GB). Writes `evs_kim_dense_exact.txt`, `_full.txt` (and `eps_kim.txt` under `:random`) in `Dynamics_kim.jl`'s format, into `output/Dynamics_kim_dense_parities` (or `output/Dynamics_kim_dense` for `:string`). Runs go in parallel, one per Julia thread; outputs don't depend on the thread count. See test/CONVENTIONS.md §2 "dense_kim.jl". |
| `TransferredMag_varparams.jl` | CAMPS-PP transferred-magnetization dynamics over a grid of doping counts (exactly n doped gate triples per sample) and domain-wall parameters μ. Samples run in parallel threads (`-t`); each sample has its own seed, so results don't depend on the thread count. |
| `switch_optimization.jl` | CAMPS-PP computation time on random rotation circuits as a function of the switch point (how many gates are left to PP). |
| `Comptime_ratios.jl` | Exact CAMPS vs PP computation time on random rotation circuits, vs the aspect ratio t/N at fixed N. |
| `Comptime_3_squarecirc.jl` | Exact CAMPS, PP and MPS computation time on square (t = N) random rotation circuits, vs N. |
| `Randrot_complexity.jl` | Entanglement and stabilizer Rényi entropy after t layers of (random Clifford, random Pauli rotation), vs t/N; also saves two plots. |

Remote runs: `scripts/remote/run.sh -t 1 Comptime_prob_tm.jl samples=25` on the target,
then `scripts/remote/fetch.sh <run id>` locally (see `scripts/remote/README.md`).

## Tests

```bash
julia test/runtests.jl                         # fast tier, ~3 min
STABSANDWICH_SLOW=1 julia test/runtests.jl     # adds the slow checks
```

## References
G. E. Fux, B. Béri, R. Fazio, and E. Tirrito, “Disentangling Magic States with Classically Simulable Quantum Circuits,” Phys. Rev. Lett., vol. 135, no. 26, Dec. 2025, doi: [10.1103/ggp1-byj1](https://doi.org/10.1103/ggp1-byj1).

Z. Liu and B. K. Clark, “Classical simulability of Clifford+T circuits with Clifford-augmented matrix product states,” Aug. 26, 2025, arXiv:2412.17209. doi: [10.48550/arXiv.2412.17209](https://doi.org/10.48550/arXiv.2412.17209).

M. S. Rudolph, T. Jones, Y. Teng, A. Angrisani, and Z. Holmes, "Pauli propagation: A computational framework for simulating quantum systems." Jun. 11, 2025, arXiv:2505.21606. doi: [10.48550/arXiv.2505.21606](https://doi.org/10.48550/arXiv.2505.21606)

E. Rosenberg et al., “Dynamics of magnetization at infinite temperature in a Heisenberg spin chain,” Science, vol. 384, no. 6691, pp. 48–53, Apr. 2024, doi: [10.1126/science.adi7877](https://doi.org/10.1126/science.adi7877).
