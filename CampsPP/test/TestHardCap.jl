# The hard cap (test/CONVENTIONS.md §2 "Hard cap", and the hard-cap sentences of "CAMPS-PP
# with the search disentangler" and "Composed drivers and the deadline"; spec of 2026-12-04;
# hard-cap plan, step 2: tests before the code).
#
# Expected values: the test-side reference loop `hardcap_reference` (HardCapSpec.jl, from the
# spec and public pieces), the dense reference, the spec's consequences, and the tested
# drivers `campssrc_circuit_dynamics` with `hardcap = false` and `pauliprop_circuit_dynamics`.
# Never from the hard-cap code itself.
#
# Configurations: the spec KIM circuit (helpers.jl, `kim_pp_circuit`) at N = 6 and 8, 4 layers,
# uniform and per-site deviations, ε_Y = 0 and ≠ 0; χmax ∈ {2, 4, 8, 16}; (:chi3, :snake) and
# (:entangle, :brickwork); thl = 1e-11 (≥ 1e-11: the disentangler runs, §2). In these runs
# the bond dimension inside a layer reaches χmax, the mid-layer disentangler sometimes brings
# it back below χmax (the run goes on) and sometimes not (the run stops inside a layer); both
# are checked to happen. One truncating configuration (N = 8, thl = 0.01) has a mid-layer
# check while the run is flagged as truncated.
#
# Written before the code (step 2, gated); the gates were removed in step 4 (2026-12-04).
#
# Gates after the last layer end (allowed since step 3) are pinned with and without the hard
# cap. Not covered by any test here: that `showprogress` prints anything sensible for a mid-layer
# stop (only that it changes no result); the stop line of a run whose hard-cap stop falls on
# the last gate (the spec does not say which reason wins there).

include("HardCapSpec.jl")

"An observable that sees X/Y and is not 0 in the first KIM layers: Z_1 + ½ X_2 Y_3."
hc_obs(N) = local_z(N, 1) + pp.PauliString(N, [:X, :Y], [2, 3], 0.5)

"The KIM configurations: (name, N, εZ, εY, t)."
function hc_kim_cfgs()
  cfgs = []
  for N in (6, 8)
    push!(cfgs, ("N=$N uniform ε_Z = 0.3, ε_Y = 0", N, 0.3, 0.0, 4))
    push!(cfgs, ("N=$N uniform (ε_Z, ε_Y) = (0.23, -0.17)", N, 0.23, -0.17, 4))
    push!(cfgs, ("N=$N per-site ε_Z, ε_Y", N, 0.4 .* (2 .* rand(Xoshiro(41), N) .- 1),
                 0.4 .* (2 .* rand(Xoshiro(42), N) .- 1), 4))
    push!(cfgs, ("N=$N per-site ε_Z, ε_Y = 0", N, 0.4 .* (2 .* rand(Xoshiro(43), N) .- 1), 0.0, 4))
  end
  return cfgs
end

"Circuit, layer ends, Néel state and observable of a KIM configuration."
function hc_setup(N, εZ, εY, t)
  g, ϕ = kim_pp_circuit(εZ, t, N; εY)
  return g, ϕ, [kim_spec_L(N) * l for l in 1:t], computationalcamps(N, kim_neel(N)), hc_obs(N)
end

"Driver run with the hard cap and `track`, as a NamedTuple like the reference's."
function hc_run(ψ0, g, ϕ, thl, O; χmax, criterion, strategy, layer_ends, hardcap = true, kw...)
  ψ, s, evs, bonddims = campssrc_circuit_dynamics(ψ0, g, ϕ, thl, O; criterion, strategy,
    layer_ends, track = true, χmax, hardcap, kw...)
  return (; ψ, s, evs, bonddims)
end

"Same stop, values (to rounding), bond dimensions, final state's links and frame."
same_run(a, b) = a.s == b.s && a.bonddims == b.bonddims && maxabsdiff(a.evs, b.evs) <= 1e-12 &&
  linkdims(mt.get_mps(a.ψ)) == linkdims(mt.get_mps(b.ψ)) && frame_dagger(a.ψ) == frame_dagger(b.ψ)

const HC_THL = 1e-11
const HC_CRITS = [(:chi3, :snake), (:entangle, :brickwork)]
const HC_χS = (2, 4, 8, 16)

@testset "Hard cap" begin
  stats = Dict(k => 0 for k in ("mid stop", "mid stop after a rescue", "rescue", "record stop after a rescue",
                                "mid stop in layer 1", "hard cap changes the stop", "end reached",
                                "fired at exactly χmax"))

  @testset "campssrc with the hard cap = the reference loop, and dense" begin
    for (name, N, εZ, εY, t) in hc_kim_cfgs(), (crit, strat) in HC_CRITS, χ in HC_χS
      g, ϕ, le, ψ0, O = hc_setup(N, εZ, εY, t)
      frame0, ev0 = frame_dagger(ψ0), state_expectation(ψ0, O)
      want = hardcap_reference(ψ0, g, ϕ, HC_THL, O; χmax = χ, criterion = crit, strategy = strat, layer_ends = le)
      got = hc_run(ψ0, g, ϕ, HC_THL, O; χmax = χ, criterion = crit, strategy = strat, layer_ends = le)
      ok = same_run(got, want)
      ok || println("hard cap ≠ reference: $name, $crit, χ = $χ: s = $(got.s) vs $(want.s), ",
                    "bds = $(got.bonddims) vs $(want.bonddims)")
      @test ok
      # §2: a stop inside a layer records t = 0 and every record point before the stop gate
      nrec = want.stop == :mid ? count(<(want.s), le) : count(<=(want.s), le)
      @test length(got.evs) == length(got.bonddims) == nrec + 1
      # Exact regime: every recorded value = dense (§6, 1e-10)
      dense = dense_dynamics(N, kim_neel(N), g, ϕ, O, le)
      @test maxabsdiff(got.evs, dense[1:length(got.evs)]) <= EXACT_ATOL
      # Consequence: a run that stopped on χmax returns a state with bond dimension ≥ χmax;
      # one that reached the end without stopping has a lower one (the check can fail)
      if want.stop == :end
        @test got.s == length(g) && bonddim(got.ψ) < χ
        stats["end reached"] += 1
      else
        @test bonddim(got.ψ) >= χ
      end
      @test frame_dagger(ψ0) == frame0 && state_expectation(ψ0, O) == ev0   # input not modified
      nohc = hardcap_reference(ψ0, g, ϕ, HC_THL, O; χmax = χ, criterion = crit, strategy = strat,
                               layer_ends = le, hardcap = false)
      stats["mid stop"] += want.stop == :mid
      stats["rescue"] += want.rescued > 0
      stats["mid stop after a rescue"] += want.stop == :mid && want.rescued > 0
      stats["record stop after a rescue"] += want.stop == :record && want.rescued > 0
      stats["mid stop in layer 1"] += want.stop == :mid && want.s < le[1]
      stats["hard cap changes the stop"] += want.s != nohc.s
      stats["fired at exactly χmax"] += want.equal > 0
    end
  end

  @testset "the configurations exercise the rule ($k)" for k in sort(collect(keys(stats)))
    @test stats[k] >= 1
  end

  # Non-vacuity of the reference comparison: each wrong rule of HardCapSpec.jl gives another
  # result in some configuration of the loop above. (:noflag needs a truncated run, below;
  # :nonclifford differs only at χmax = 1, pinned in "χmax = 1".)
  @testset "the configurations tell wrong rules from the spec's" begin
    seen = Dict(v => false for v in (:strict, :nodisentangle, :soft, :atrecords, :before))
    for (name, N, εZ, εY, t) in hc_kim_cfgs(), (crit, strat) in HC_CRITS, χ in HC_χS
      all(values(seen)) && break
      g, ϕ, le, ψ0, O = hc_setup(N, εZ, εY, t)
      want = hardcap_reference(ψ0, g, ϕ, HC_THL, O; χmax = χ, criterion = crit, strategy = strat, layer_ends = le)
      for v in keys(seen)
        seen[v] && continue
        wrong = hardcap_reference(ψ0, g, ϕ, HC_THL, O; χmax = χ, criterion = crit, strategy = strat,
                                  layer_ends = le, variant = v)
        seen[v] = !same_run(wrong, want)
      end
    end
    for (v, ok) in seen
      ok || println("wrong rule $v gives the spec's result everywhere")
      @test ok
    end
  end

  # The truncation flag (§2: the disentangler no longer runs once flagged; the hard cap runs
  # it "unless the run is flagged as truncated"): N = 8, uniform ε_Z = 0.3, ε_Y = 0, thl = 0.01,
  # (:entangle, :brickwork), χmax = 8. Truncating, so no dense comparison: driver vs reference.
  @testset "truncated run: the mid-layer disentangler respects the flag" begin
    g, ϕ, le, ψ0, O = hc_setup(8, 0.3, 0.0, 4)
    kw = (χmax = 8, criterion = :entangle, strategy = :brickwork, layer_ends = le)
    want = hardcap_reference(ψ0, g, ϕ, 0.01, O; kw...)
    @test want.flagged >= 1                       # premise: a check fired while flagged
    @test !same_run(hardcap_reference(ψ0, g, ϕ, 0.01, O; kw..., variant = :noflag), want)
    @test same_run(hc_run(ψ0, g, ϕ, 0.01, O; kw...), want)
  end

  @testset "hardcap = false is the behaviour without the keyword" begin
    for (name, N, εZ, εY, t) in hc_kim_cfgs()[[2, 7]], (crit, strat) in HC_CRITS, χ in (nothing, 4, 8)
      g, ϕ, le, ψ0, O = hc_setup(N, εZ, εY, t)
      ψa, sa, evsa, bdsa = campssrc_circuit_dynamics(ψ0, g, ϕ, HC_THL, O; criterion = crit,
        strategy = strat, layer_ends = le, track = true, χmax = χ)
      b = hc_run(ψ0, g, ϕ, HC_THL, O; χmax = χ, criterion = crit, strategy = strat, layer_ends = le,
                 hardcap = false)
      @test b.s == sa && b.evs == evsa && b.bonddims == bdsa && frame_dagger(b.ψ) == frame_dagger(ψa)
      # and the spec's campssrc (the reference without the hard cap)
      @test same_run(b, hardcap_reference(ψ0, g, ϕ, HC_THL, O; χmax = χ, criterion = crit,
                                          strategy = strat, layer_ends = le, hardcap = false))
      # without track: (ψ, i, evs)
      r = campssrc_circuit_dynamics(ψ0, g, ϕ, HC_THL, O; criterion = crit, strategy = strat,
        layer_ends = le, χmax = χ, hardcap = false)
      @test length(r) == 3 && r[2] == sa && r[3] == evsa
    end
  end

  # -- Consequences (§2 "Hard cap", "Consequences") ------------------------------------------

  # With layer_ends = nothing every gate is a record point, so hardcap changes nothing.
  # Negative: with layer ends, it changes the stop (stats above, "hard cap changes the stop").
  @testset "layer_ends = nothing: hardcap changes nothing" begin
    every_gate = only(filter(c -> c.layer_ends === nothing, small_configs()))
    cases = [(hc_setup(6, 0.23, -0.17, 2)[[1, 2, 4, 5]]..., "KIM N=6, 2 layers"),
             (every_gate.gates, every_gate.phases, computationalcamps(every_gate.N, every_gate.ones),
              test_observable(every_gate.N, every_gate.ones), every_gate.name)]
    nstop = 0
    for (g, ϕ, ψ0, O, name) in cases, (crit, strat) in HC_CRITS, χ in (1, 2, 4, 8)
      a = hc_run(ψ0, g, ϕ, HC_THL, O; χmax = χ, criterion = crit, strategy = strat, layer_ends = nothing)
      b = hc_run(ψ0, g, ϕ, HC_THL, O; χmax = χ, criterion = crit, strategy = strat, layer_ends = nothing,
                 hardcap = false)
      @test same_run(a, b)
      nstop += a.s < length(g)
    end
    @test nstop >= 1                            # some of these runs stop on χmax
  end

  # Up to the first gate at which the check fires the run equals the one without the hard
  # cap; so a χmax above every bond dimension on N qubits (2^⌊N/2⌋) gives equal results.
  # Negative: a χmax reached inside a layer gives a different result.
  @testset "χmax > 2^⌊N/2⌋: equal to hardcap = false" begin
    ndiff = 0
    for (name, N, εZ, εY, t) in hc_kim_cfgs()[[2, 3, 6, 8]], (crit, strat) in HC_CRITS
      g, ϕ, le, ψ0, O = hc_setup(N, εZ, εY, t)
      for χ in (2^fld(N, 2) + 1, 4)
        a = hc_run(ψ0, g, ϕ, HC_THL, O; χmax = χ, criterion = crit, strategy = strat, layer_ends = le)
        b = hc_run(ψ0, g, ϕ, HC_THL, O; χmax = χ, criterion = crit, strategy = strat, layer_ends = le,
                   hardcap = false)
        if χ > 2^fld(N, 2)
          @test same_run(a, b) && a.s == length(g)
        else
          ndiff += !same_run(a, b)
        end
      end
    end
    @test ndiff >= 1
  end

  # χmax = 1: every state has bond dimension ≥ 1, so the run stops after gate 1 unless gate 1
  # is a record point (then it stops there, as without the hard cap). KIM gate 1 is a ZZ
  # Clifford, so a rule that checks only after non-Clifford gates stops later.
  @testset "χmax = 1" begin
    for (crit, strat) in HC_CRITS
      g, ϕ, le, ψ0, O = hc_setup(6, 0.23, -0.17, 2)
      @test hc_isclifford(ϕ[1]) && !(1 in le)  # premise
      r = hc_run(ψ0, g, ϕ, HC_THL, O; χmax = 1, criterion = crit, strategy = strat, layer_ends = le)
      @test r.s == 1 && length(r.evs) == 1 && r.bonddims == [1]
      @test maxabsdiff(r.evs, [real(state_expectation(ψ0, O))]) <= 1e-12
      @test r.s != hardcap_reference(ψ0, g, ϕ, HC_THL, O; χmax = 1, criterion = crit, strategy = strat,
                                     layer_ends = le, variant = :nonclifford).s
      # Without the hard cap: the first record point
      @test hc_run(ψ0, g, ϕ, HC_THL, O; χmax = 1, criterion = crit, strategy = strat, layer_ends = le,
                   hardcap = false).s == le[1]
      # Gate 1 a record point: stops there, recorded (layer_ends = nothing, or a first layer
      # of one gate)
      for le1 in (nothing, [1; le])
        r = hc_run(ψ0, g, ϕ, HC_THL, O; χmax = 1, criterion = crit, strategy = strat, layer_ends = le1)
        @test r.s == 1 && length(r.evs) == 2 && length(r.bonddims) == 2
        @test maxabsdiff(r.evs, dense_dynamics(6, kim_neel(6), g, ϕ, O, [1])) <= EXACT_ATOL
      end
      mktempdir() do dir
        p = joinpath(dir, "chi1.txt")
        campssrc_circuit_dynamics(ψ0, g, ϕ, HC_THL, O, p; criterion = crit, strategy = strat,
          layer_ends = le, χmax = 1, hardcap = true)
        @test filter(l -> occursin("stopped at gate", l), readlines(p)) ==
              ["# CAMPS (SVD) stopped at gate 1 (bond dim. ≥ 1)"]
      end
    end
  end

  # -- A stop inside a layer: what is recorded and written ------------------------------------

  @testset "mid-layer stop: values, track and the output file" begin
    # N = 6, uniform (0.23, −0.17), (:chi3, :snake), χmax = 4: stops inside layer 2;
    # (:entangle, :brickwork), χmax = 2: stops inside layer 1 (nothing after t = 0)
    for (crit, strat, χ, layer) in ((:chi3, :snake, 4, 2), (:entangle, :brickwork, 2, 1))
      g, ϕ, le, ψ0, O = hc_setup(6, 0.23, -0.17, 4)
      want = hardcap_reference(ψ0, g, ϕ, HC_THL, O; χmax = χ, criterion = crit, strategy = strat, layer_ends = le)
      @test want.stop == :mid && count(<(want.s), le) == layer - 1      # premise
      s = want.s
      mktempdir() do dir
        p = joinpath(dir, "mid.txt")
        ψ, i, evs = campssrc_circuit_dynamics(ψ0, g, ϕ, HC_THL, O, p; criterion = crit, strategy = strat,
          layer_ends = le, χmax = χ, hardcap = true)
        @test i == s && length(evs) == layer && maxabsdiff(evs, want.evs) <= 1e-12
        lines = filter(!isempty ∘ strip, readlines(p))
        rows = [split(l, '\t') for l in lines if !startswith(l, '#')]
        @test [parse(Int, r[1]) for r in rows] == collect(0:layer-1)
        @test maxabsdiff([parse(Float64, r[2]) for r in rows], want.evs) <= 1e-12
        @test filter(l -> occursin("stopped at gate", l), lines) ==
              ["# CAMPS (SVD) stopped at gate $s (bond dim. ≥ $χ)"]
        @test bonddim(ψ) == bonddim(want.ψ) && frame_dagger(ψ) == frame_dagger(want.ψ)
      end
      # The arity without `output` is the same call; showprogress only adds output
      r = hc_run(ψ0, g, ϕ, HC_THL, O; χmax = χ, criterion = crit, strategy = strat, layer_ends = le)
      @test same_run(r, want)
      rq = redirect_stdio(stdout = devnull, stderr = devnull) do
        hc_run(ψ0, g, ϕ, HC_THL, O; χmax = χ, criterion = crit, strategy = strat, layer_ends = le,
               showprogress = true)
      end
      @test same_run(rq, want)
    end
  end

  # -- campssrcpp with the hard cap (§2 "CAMPS-PP with the search disentangler") -------------
  # Reference: the CAMPS part from the reference loop with χmax = χ, then the tested PP
  # continuation from its state after s_switch gates (exact PP: thl = 0, no Nmax).

  # Values normalised as the drivers' default (§2 "Normalised values"):
  # the CAMPS part by the reference loop, PP's unnormalised values divided by ⟨ψ_switch|ψ_switch⟩.
  function hc_srcpp_reference(ψ0, χ, camps_thl, thl, Nmax, g, ϕ, O; criterion, strategy, layer_ends,
                              normalized = true)
    r = hardcap_reference(ψ0, g, ϕ, camps_thl, O; χmax = χ, criterion, strategy, layer_ends, normalized)
    s, evs_p, nterms, avgweights, avgcoeffs = pauliprop_circuit_dynamics(r.ψ, r.s, g, ϕ, thl, Nmax, O;
      layer_ends, track = true)
    normalized && (evs_p = evs_p ./ norm(r.ψ)^2)
    return (evs = [r.evs; evs_p], s, bonddims = r.bonddims, nterms, avgweights, avgcoeffs, s_switch = r.s,
            stop = r.stop, discw = r.discw)
  end
  function hc_srcpp_run(args...; kw...)
    evs, s, bonddims, nterms, avgweights, avgcoeffs, s_switch =
      campssrcpp_circuit_dynamics(args...; kw..., track = true)
    return (; evs, s, bonddims, nterms, avgweights, avgcoeffs, s_switch)
  end
  same_srcpp(a, b) = a.s == b.s && a.s_switch == b.s_switch && a.bonddims == b.bonddims &&
    a.nterms == b.nterms && maxabsdiff(a.evs, b.evs) <= 1e-12 &&
    maxabsdiff(a.avgweights, b.avgweights) <= 1e-12 && maxabsdiff(a.avgcoeffs, b.avgcoeffs) <= 1e-12
  big = typemax(Int)                 # no Nmax

  @testset "campssrcpp with the hard cap = reference, and dense" begin
    nmid = nchanged = 0
    for (name, N, εZ, εY, t) in hc_kim_cfgs()[1:4], (crit, strat) in HC_CRITS, χ in (1, 2, 4, 8, 16)
      g, ϕ, le, ψ0, O = hc_setup(N, εZ, εY, t)
      M = length(g)
      want = hc_srcpp_reference(ψ0, χ, HC_THL, 0.0, big, g, ϕ, O; criterion = crit, strategy = strat, layer_ends = le)
      got = hc_srcpp_run(ψ0, χ, HC_THL, 0.0, big, g, ϕ, O; criterion = crit, strategy = strat,
                         layer_ends = le, hardcap = true)
      @test same_srcpp(got, want)
      @test got.s == M && maxabsdiff(got.evs, dense_dynamics(N, kim_neel(N), g, ϕ, O, le)) <= EXACT_ATOL
      # Lists: campssrc's bond dimensions, then PP's hand-over entry and one entry per PP
      # record point; after a switch inside a layer PP's first record point is that layer's end
      @test length(got.bonddims) == count(<=(got.s_switch), le) + 1
      @test length(got.nterms) == count(>(got.s_switch), le) + 1
      @test length(got.evs) == length(le) + 1
      χ == 1 && @test got.s_switch == 1        # KIM gate 1 is not a record point
      nmid += !(got.s_switch in le) && got.s_switch < M
      # The switch moves with the hard cap (a campssrcpp that doesn't pass it on fails here)
      off = hc_srcpp_run(ψ0, χ, HC_THL, 0.0, big, g, ϕ, O; criterion = crit, strategy = strat,
                         layer_ends = le, hardcap = false)
      nchanged += off.s_switch != got.s_switch
      # Without track, and the arity with output = nothing
      evs2, s2 = campssrcpp_circuit_dynamics(ψ0, χ, HC_THL, 0.0, big, g, ϕ, O; criterion = crit,
        strategy = strat, layer_ends = le, hardcap = true)
      @test s2 == got.s && maxabsdiff(evs2, got.evs) <= 1e-12
      evs3, s3 = campssrcpp_circuit_dynamics(ψ0, χ, HC_THL, 0.0, big, g, ϕ, O, nothing; criterion = crit,
        strategy = strat, layer_ends = le, hardcap = true)
      @test s3 == got.s && maxabsdiff(evs3, got.evs) <= 1e-12
    end
    @test nmid >= 1 && nchanged >= 1
  end

  @testset "campssrcpp: hardcap = false is the behaviour without the keyword" begin
    for χ in (2, 4, 8)
      g, ϕ, le, ψ0, O = hc_setup(6, 0.23, -0.17, 4)
      a = hc_srcpp_run(ψ0, χ, HC_THL, 0.0, big, g, ϕ, O; layer_ends = le)
      b = hc_srcpp_run(ψ0, χ, HC_THL, 0.0, big, g, ϕ, O; layer_ends = le, hardcap = false)
      @test a == b
    end
  end

  # The hard-cap stop on the last gate of the circuit: the CAMPS part reaches the end, so PP
  # adds no value and s_switch = length(gates). (A circuit cut at a mid-layer stop gate.)
  @testset "campssrcpp: hard-cap switch at the last gate" begin
    g, ϕ, le, ψ0, O = hc_setup(6, 0.23, -0.17, 4)
    full = hardcap_reference(ψ0, g, ϕ, HC_THL, O; χmax = 4, criterion = :chi3, strategy = :snake, layer_ends = le)
    @test full.stop == :mid                     # premise
    s = full.s
    lec = filter(<=(s), le)
    got = hc_srcpp_run(ψ0, 4, HC_THL, 0.0, big, g[1:s], ϕ[1:s], O; criterion = :chi3, strategy = :snake,
                       layer_ends = lec, hardcap = true)
    @test got.s_switch == got.s == s
    @test got.nterms == [length(O)] && maxabsdiff(got.evs, full.evs) <= 1e-12
  end

  @testset "campssrcpp: output file with a switch inside a layer" begin
    g, ϕ, le, ψ0, O = hc_setup(6, 0.23, -0.17, 4)
    M = length(g)
    want = hc_srcpp_reference(ψ0, 4, HC_THL, 0.0, big, g, ϕ, O; criterion = :chi3, strategy = :snake, layer_ends = le)
    sw = want.s_switch
    lc = count(<(sw), le)                       # layers the CAMPS part recorded
    @test want.stop == :mid && lc >= 1          # premise: inside layer lc + 1 ≥ 2
    mktempdir() do dir
      p = joinpath(dir, "srcpp.txt")
      evs, s = campssrcpp_circuit_dynamics(ψ0, 4, HC_THL, 0.0, big, g, ϕ, O, p; criterion = :chi3,
        strategy = :snake, layer_ends = le, hardcap = true)
      seq = [startswith(x, '#') ? :stop : parse(Int, split(x, '\t')[1])
             for x in eachline(p) if !isempty(strip(x))]
      @test seq == [collect(0:lc); :stop; collect(lc+1:length(le)); :stop]
      stops = filter(x -> occursin("stopped at gate", x), readlines(p))
      @test length(stops) == 2 && stops[1] == "# CAMPS (SVD) stopped at gate $sw (bond dim. ≥ 4)"
      @test occursin("stopped at gate $M ", stops[2]) && occursin("end of circuit", stops[2])
      rows = [split(x, '\t') for x in eachline(p) if !isempty(strip(x)) && !startswith(x, '#')]
      @test maxabsdiff([parse(Float64, r[2]) for r in rows], want.evs) <= 1e-12
    end
  end

  # -- Deadline with a stop inside a layer (§2: the deadline is checked only at record points;
  # the composed driver hands over unless the deadline had passed at the CAMPS part's last
  # record point after t = 0, or when it recorded nothing after t = 0) ------------------------

  @testset "deadline: campssrc with a mid-layer stop" begin
    g, ϕ, le, ψ0, O = hc_setup(6, 0.23, -0.17, 4)
    for (crit, strat, χ) in ((:entangle, :brickwork, 2), (:chi3, :snake, 4))
      want = hardcap_reference(ψ0, g, ϕ, HC_THL, O; χmax = χ, criterion = crit, strategy = strat, layer_ends = le)
      @test want.stop == :mid                   # premise
      mktempdir() do dir
        p = joinpath(dir, "dl.txt")
        r = hc_run(ψ0, g, ϕ, HC_THL, O; χmax = χ, criterion = crit, strategy = strat, layer_ends = le,
                   deadline = time() - 1)
        campssrc_circuit_dynamics(ψ0, g, ϕ, HC_THL, O, p; criterion = crit, strategy = strat,
          layer_ends = le, χmax = χ, hardcap = true, deadline = time() - 1)
        st = only(filter(l -> occursin("stopped at gate", l), readlines(p)))
        if want.s < le[1]
          # stop inside layer 1: no record point reached, the deadline never checked
          @test same_run(r, want)
          @test st == "# CAMPS (SVD) stopped at gate $(want.s) (bond dim. ≥ $χ)"
        else
          # the past deadline stops the run at record point 1, before the hard cap fires
          @test r.s == le[1] && length(r.evs) == 2 && maxabsdiff(r.evs, want.evs[1:2]) <= 1e-12
          @test occursin("stopped at gate $(le[1]) ", st) && occursin("(wall time)", st)
        end
      end
    end
  end

  @testset "deadline: campssrcpp switching inside layer 1 hands over (nothing recorded)" begin
    g, ϕ, le, ψ0, O = hc_setup(6, 0.23, -0.17, 4)
    full = hc_srcpp_reference(ψ0, 2, HC_THL, 0.0, big, g, ϕ, O; criterion = :entangle,
                              strategy = :brickwork, layer_ends = le)
    @test full.s_switch < le[1]                 # premise
    mktempdir() do dir
      p = joinpath(dir, "dl.txt")
      evs, s, bds, nterms, _, _, s_switch = campssrcpp_circuit_dynamics(ψ0, 2, HC_THL, 0.0, big, g, ϕ, O, p;
        criterion = :entangle, strategy = :brickwork, layer_ends = le, track = true, hardcap = true,
        deadline = time() - 1)
      @test s_switch == full.s_switch && s == le[1]
      @test length(evs) == 2 && maxabsdiff(evs, full.evs[1:2]) <= 1e-12
      @test bds == [1] && nterms == full.nterms[1:2]
      st = filter(l -> occursin("stopped at gate", l), readlines(p))
      @test length(st) == 2
      @test st[1] == "# CAMPS (SVD) stopped at gate $s_switch (bond dim. ≥ 2)"
      @test occursin("stopped at gate $(le[1]) ", st[2]) && occursin("(wall time)", st[2])
    end
  end

  # A deadline that passes at the (k+1)-th comparison (FlipDL, TestTimeEvolution.jl), with a
  # switch inside layer 2. For every k: the run stops at a record point n with the unlimited
  # run's values; s_switch is the unlimited run's unless the CAMPS part stopped first; the
  # PP part starts after a mid-layer switch as long as the deadline had not passed at record
  # point 1 (a driver that takes the deadline at the switch gate instead skips PP and stops
  # at the switch gate, not at a record point). Some k: CAMPS stops at record point 1; some
  # k: PP starts and stops on the deadline at its first record point, the end of layer 2.
  @testset "deadline passing mid-run: campssrcpp with a switch inside layer 2" begin
    g, ϕ, le, ψ0, O = hc_setup(6, 0.23, -0.17, 3)
    M = length(g)
    kw = (criterion = :chi3, strategy = :snake, layer_ends = le, hardcap = true)
    full = hc_srcpp_run(ψ0, 4, HC_THL, 0.0, big, g, ϕ, O; kw...)
    sw = full.s_switch
    @test le[1] < sw < le[2] && full.s == M     # premise
    prefix(a, b) = length(a) <= length(b) && maxabsdiff(a, b[1:length(a)]) <= 1e-12
    seen = Tuple{Int, Int}[]
    mktempdir() do dir
      for k in 0:8
        p = joinpath(dir, "k$k.txt")
        got = hc_srcpp_run(ψ0, 4, HC_THL, 0.0, big, g, ϕ, O, p; kw..., deadline = FlipDL(k))
        n = length(got.evs) - 1
        push!(seen, (got.s_switch, got.s))
        @test 1 <= n <= length(le) && got.s == le[n]
        @test prefix(got.evs, full.evs)
        @test got.s_switch == min(sw, got.s)
        @test got.nterms == full.nterms[1:length(got.nterms)]
        st = filter(l -> occursin("stopped at gate", l), readlines(p))
        @test length(st) == (got.s > got.s_switch ? 2 : 1)
        got.s < M && @test occursin("stopped at gate $(got.s) ", last(st)) && occursin("(wall time)", last(st))
      end
    end
    @test issorted(last.(seen)) && last(seen) == (sw, M)
    @test (le[1], le[1]) in seen                # CAMPS part stopped first: no PP
    @test (sw, le[2]) in seen                   # mid-layer hand-over, PP stops at layer 2
  end

  # Gates after the last record point (§2 "Recording": record points are the gate indices in
  # `layer_ends`; with χmax not reached a run goes to the end of the circuit): applied, not
  # recorded, and the run ends at the last gate with the end-of-circuit stop line. Step 3
  # made this work (it raised a BoundsError before); with the hard cap and a χmax never
  # reached, the same.
  @testset "gates after the last layer end" begin
    g, ϕ, le, ψ0, O = hc_setup(6, 0.23, -0.17, 3)
    M = le[2] + 5                                 # two layers and 5 gates of the third
    g, ϕ, le = g[1:M], ϕ[1:M], le[1:2]
    dense = dense_dynamics(6, kim_neel(6), g, ϕ, O, le)
    for (hc, χ) in ((false, nothing), (false, 2^3 + 1), (true, 2^3 + 1))   # χ above every bond dimension at N = 6
      want = hardcap_reference(ψ0, g, ϕ, HC_THL, O; χmax = χ, criterion = :chi3, strategy = :snake,
                               layer_ends = le, hardcap = hc)
      @test want.s == M && want.stop == :end
      mktempdir() do dir
        p = joinpath(dir, "tail.txt")
        ψ, s, evs, bds = campssrc_circuit_dynamics(ψ0, g, ϕ, HC_THL, O, p; criterion = :chi3, strategy = :snake,
          layer_ends = le, track = true, χmax = χ, hardcap = hc)
        @test same_run((; ψ, s, evs, bonddims = bds), want)
        @test s == M && length(evs) == 3 && maxabsdiff(evs, dense) <= EXACT_ATOL
        @test filter(l -> occursin("stopped at gate", l), readlines(p)) ==
              ["# CAMPS (SVD) stopped at gate $M (end of circuit)"]
      end
    end
  end

  # -- Refusals (§2 "Hard cap", "Invalid input": ArgumentError) -------------------------------

  @testset "refusals" begin
    g, ϕ, le, ψ0, O = hc_setup(6, 0.23, -0.17, 1)
    mktempdir() do dir
      p = joinpath(dir, "out.txt")
      # hardcap = true without χmax (omitted, or nothing), both arities
      @test_throws ArgumentError campssrc_circuit_dynamics(ψ0, g, ϕ, HC_THL, O; layer_ends = le, hardcap = true)
      @test_throws ArgumentError campssrc_circuit_dynamics(ψ0, g, ϕ, HC_THL, O; layer_ends = le, hardcap = true,
        χmax = nothing)
      @test_throws ArgumentError campssrc_circuit_dynamics(ψ0, g, ϕ, HC_THL, O, p; layer_ends = le, hardcap = true)
      # a hardcap that is not a Bool, both arities, with χmax
      for bad in (1, 0, 1.0, "true", Symbol("true"), nothing, missing)
        @test_throws ArgumentError campssrc_circuit_dynamics(ψ0, g, ϕ, HC_THL, O; layer_ends = le, χmax = 4,
          hardcap = bad)
        @test_throws ArgumentError campssrc_circuit_dynamics(ψ0, g, ϕ, HC_THL, O, p; layer_ends = le, χmax = 4,
          hardcap = bad)
      end
      # The default needs no χmax
      @test campssrc_circuit_dynamics(ψ0, g, ϕ, HC_THL, O; layer_ends = le, hardcap = false)[2] == length(g)
    end
    g, ϕ, le, ψ0, O = hc_setup(6, 0.23, -0.17, 1)
    for bad in (1, 0, 1.0, "true", Symbol("true"), nothing, missing)
      @test_throws ArgumentError campssrcpp_circuit_dynamics(ψ0, 4, HC_THL, 0.0, big, g, ϕ, O;
        layer_ends = le, hardcap = bad)
      @test_throws ArgumentError campssrcpp_circuit_dynamics(ψ0, 4, HC_THL, 0.0, big, g, ϕ, O, nothing;
        layer_ends = le, hardcap = bad)
    end
  end
end
