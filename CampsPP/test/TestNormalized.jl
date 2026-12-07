# Normalised values (test/CONVENTIONS.md §2 "Normalised values", "CAMPS-PP with the search
# disentangler" ("Values", "Returns"), §6 "Norm drift"; spec of 2026-12-07; hard-cap plan,
# step 6: tests written before the code; the gates were removed on 2026-12-07, at switch-on).
#
# Expected values: the reference loop `hardcap_reference` (HardCapSpec.jl, from the spec and
# public pieces: `apply!`, the layer-end disentangler, `norm`, and `expectation` without its
# `normalized` keyword; values divided by norm(ψ)² there, w = 1 − norm(ψ)²/norm(ψ(0))²); the
# tested PP driver with its default (unnormalised) values, divided by ⟨ψ_switch|ψ_switch⟩ here;
# the dense reference (exact regime); and the spec's consequences. Never from the new code.
#
# Configurations. Truncating, where normalising changes the values visibly:
#   TR6: KIM N = 6, 3 layers, (ε_Z, ε_Y) = (0.3, −0.2), camps_thl = 0.2 (the configuration of
#        "campssrcpp: normalized = false, …" in TestTimeEvolution.jl; norm² < 0.9 by layer 1);
#   TR8: KIM N = 8, 4 layers, ε_Z = 0.3, ε_Y = 0, thl = 0.01 (TestHardCap.jl's truncated run;
#        with χmax = 8 and the hard cap a mid-layer check fires while flagged).
# Exact: KIM N = 6, 4 layers, (0.23, −0.17), thl = 1e-11, against dense.
# Observable Z_1 + ½ X_2 Y_3 (`hc_obs`); circuits, layer ends and the Néel state from
# `hc_setup` (TestHardCap.jl, included before this file).
#
# Wrong implementations these configurations tell apart (premises below): dividing by ‖ψ‖
# instead of ‖ψ‖²; renormalising the state in place (the returned norm, and the truncation
# flag, which then never fires: the reference's `:neverflag` variant gives other bond
# dimensions or values); w recorded one record point off; normalising only one part of
# campssrcpp; an entry of w for a stop inside a layer.
#
# Not covered by any test: that w and the value are taken before rather than after the
# layer-end disentangler (it is exact, so the norm differs only by rounding there); that the
# progress lines are unchanged.

"Truncating configurations: (name, g, ϕ, le, ψ0, O, thl)."
function nz_cfgs()
  out = []
  g, ϕ, le, ψ0, O = hc_setup(6, 0.3, -0.2, 3)
  push!(out, (name = "TR6: KIM N=6 (0.3, −0.2), thl = 0.2", g, ϕ, le, ψ0, O, thl = 0.2))
  g, ϕ, le, ψ0, O = hc_setup(8, 0.3, 0.0, 4)
  push!(out, (name = "TR8: KIM N=8 ε_Z = 0.3, thl = 0.01", g, ϕ, le, ψ0, O, thl = 0.01))
  return out
end

"campssrc with `track` as a NamedTuple (the 5-tuple of §2 \"Discarded weight\")."
function nz_src(cfg, out...; kw...)
  r = campssrc_circuit_dynamics(cfg.ψ0, cfg.g, cfg.ϕ, cfg.thl, cfg.O, out...; layer_ends = cfg.le,
                                track = true, kw...)
  @test length(r) == 5
  ψ, s, evs, bonddims, discw = r
  return (; ψ, s, evs, bonddims, discw)
end

"The spec's campssrc (no budget, no hard cap unless given) by the reference loop."
nz_ref(cfg; kw...) = hardcap_reference(cfg.ψ0, cfg.g, cfg.ϕ, cfg.thl, cfg.O; layer_ends = cfg.le,
                                       χmax = nothing, hardcap = false, kw...)

"Same run: stop, bond dimensions, final state (links, frame, norm²), values and w to rounding."
same_nz(a, r) = a.s == r.s && a.bonddims == r.bonddims &&
  linkdims(mt.get_mps(a.ψ)) == linkdims(mt.get_mps(r.ψ)) && frame_dagger(a.ψ) == frame_dagger(r.ψ) &&
  abs(norm(a.ψ)^2 - norm(r.ψ)^2) <= 1e-12 && maxabsdiff(a.evs, r.evs) <= 1e-12 &&
  maxabsdiff(a.discw, r.discw) <= 1e-12

"Two runs equal in everything but the values (§2: `normalized` changes only the values)."
same_but_values(a, b) = a.s == b.s && a.bonddims == b.bonddims && a.discw == b.discw &&
  linkdims(mt.get_mps(a.ψ)) == linkdims(mt.get_mps(b.ψ)) && frame_dagger(a.ψ) == frame_dagger(b.ψ) &&
  norm(a.ψ) == norm(b.ψ)

"§2 consequence: value(true) = value(false) / ((1 − w)·⟨ψ(0)|ψ(0)⟩) at every record point."
consequence_holds(t, f, n0sq) = length(t.evs) == length(f.evs) == length(t.discw) &&
  all(isapprox(vt, vf / ((1 - w) * n0sq); rtol = 1e-11, atol = 1e-13)
      for (vt, vf, w) in zip(t.evs, f.evs, t.discw))

"Data rows `(index, value)` and the other lines of an output file."
function nz_file(path)
  ls = readlines(path)
  data = [(parse(Int, split(l, '\t')[1]), parse(Float64, split(l, '\t')[2]))
          for l in ls if !isempty(strip(l)) && !startswith(l, '#')]
  return data, [l for l in ls if isempty(strip(l)) || startswith(l, '#')]
end

const NZ_CRITS = [(:chi3, :snake), (:entangle, :brickwork)]

@testset "Normalised values" begin
  # -- campssrc_circuit_dynamics ---------------------------------------------------------------

  # Premises over all configurations and settings of the next testset (a run with the hard cap
  # can stop before anything is truncated, and in some runs the flag changes nothing)
  nz_seen = Dict("values change" => false, "w passes thl" => false, "flag matters" => false,
                 "w moves between record points" => false, "a truncating run" => false)

  @testset "campssrc vs the reference: $(cfg.name), ($crit, $strat)" for cfg in nz_cfgs(), (crit, strat) in NZ_CRITS
    let
      n0sq = norm(cfg.ψ0)^2
      seen = nz_seen
      for kw in ((;), (χmax = 8, hardcap = true))
        kws = (criterion = crit, strategy = strat, kw...)
        t = nz_src(cfg; kws..., normalized = true)
        f = nz_src(cfg; kws..., normalized = false)
        d = nz_src(cfg; kws...)
        rt = nz_ref(cfg; kws..., normalized = true)
        rf = nz_ref(cfg; kws..., normalized = false)
        @test same_nz(t, rt)
        @test same_nz(f, rf)
        # the default is true
        @test d.evs == t.evs && same_but_values(d, t)
        # only the values change
        @test same_but_values(t, f)
        # discarded weight: one per bond dimension, 0 at t = 0, non-decreasing up to rounding
        @test length(t.discw) == length(t.bonddims) == length(t.evs)
        @test abs(t.discw[1]) <= 1e-14
        @test all(t.discw[l+1] >= t.discw[l] - 1e-13 for l in 1:length(t.discw)-1)
        # the consequence of §2
        @test consequence_holds(t, f, n0sq)
        seen["values change"] |= maxabsdiff(t.evs, f.evs) > 1e-2
        seen["w passes thl"] |= t.discw[end] > cfg.thl
        if t.discw[end] > 1e-3                     # a run that truncated visibly
          seen["a truncating run"] = true
          # negative of the consequence: ‖ψ‖ instead of ‖ψ‖²
          @test !consequence_holds((evs = f.evs ./ sqrt.(1 .- t.discw), discw = t.discw), f, n0sq)
          # renormalising in place: the returned norm would be 1
          @test norm(t.ψ)^2 < n0sq * (1 - 1e-3)
        end
        # … and the flag would never fire
        rn = nz_ref(cfg; kws..., normalized = true, variant = :neverflag)
        seen["flag matters"] |= rn.bonddims != rt.bonddims || maxabsdiff(rn.evs, rt.evs) > 1e-6
        # w recorded one record point off: differs from the reference's
        seen["w moves between record points"] |= maxabsdiff([0.0; rt.discw[1:end-1]], rt.discw) > 1e-6 &&
                                                 maxabsdiff([rt.discw[2:end]; rt.discw[end]], rt.discw) > 1e-6
      end
    end
  end
  @testset "campssrc vs the reference: premises over all runs" begin
    let
      for (k, v) in nz_seen
        @test v
        v || println("premise not met: ", k)
      end
    end
  end

  # A stop inside a layer (hard cap) records nothing, so it adds no w (as no bond dimension).
  @testset "campssrc: a stop inside a layer adds no discarded weight" begin
    let
      nmid = 0
      g, ϕ, le, ψ0, O = hc_setup(6, 0.23, -0.17, 4)
      cfgs = [nz_cfgs(); (name = "exact N=6", g, ϕ, le, ψ0, O, thl = HC_THL)]
      for cfg in cfgs, (crit, strat) in NZ_CRITS, χ in (2, 4, 8)
        kws = (criterion = crit, strategy = strat, χmax = χ, hardcap = true)
        r = nz_ref(cfg; kws..., normalized = true)
        r.stop == :mid || continue
        nmid += 1
        t = nz_src(cfg; kws..., normalized = true)
        @test same_nz(t, r)
        @test length(t.discw) == length(t.bonddims) == length(t.evs) == count(<=(t.s), cfg.le) + 1
      end
      @test nmid >= 2                              # premise: stops inside a layer happen
    end
  end

  @testset "campssrc: output file, stop line, return without track ($(cfg.name))" for cfg in nz_cfgs()
    let
      for kw in ((;), (χmax = 8, hardcap = true))
        mktempdir() do dir
          runs = Dict(v => nz_src(cfg, joinpath(dir, "$v.txt"); kw..., normalized = v) for v in (true, false))
          files = Dict(v => nz_file(joinpath(dir, "$v.txt")) for v in (true, false))
          for v in (true, false)
            data, _ = files[v]
            @test maxabsdiff(last.(data), runs[v].evs) <= 1e-12            # written = returned
          end
          # Everything but the values is the same: indices, comment lines (stop line), blanks
          @test first.(files[true][1]) == first.(files[false][1])
          @test files[true][2] == files[false][2]
          @test any(startswith(l, "# CAMPS (SVD) stopped at gate $(runs[true].s) ") for l in files[true][2])
          @test same_but_values(runs[true], runs[false])
        end
        # Without track: (ψ, i, evs), the same values; the default is true
        for v in (true, false)
          r = campssrc_circuit_dynamics(cfg.ψ0, cfg.g, cfg.ϕ, cfg.thl, cfg.O; layer_ends = cfg.le, kw...,
                                        normalized = v)
          @test length(r) == 3 && r[3] == nz_src(cfg; kw..., normalized = v).evs
        end
        r = campssrc_circuit_dynamics(cfg.ψ0, cfg.g, cfg.ϕ, cfg.thl, cfg.O; layer_ends = cfg.le, kw...)
        @test length(r) == 3 && r[3] == nz_src(cfg; kw..., normalized = true).evs
      end
    end
  end

  # Exact regime (§2 "Consequences", §6): |w| at the rounding drift, both settings = dense.
  @testset "campssrc: exact regime, both settings = dense" begin
    let
      g, ϕ, le, ψ0, O = hc_setup(6, 0.23, -0.17, 4)
      cfg = (; g, ϕ, le, ψ0, O, thl = HC_THL)
      dense = dense_dynamics(6, kim_neel(6), g, ϕ, O, le)
      @test maximum(abs, dense[2:end]) > 0.05
      for (crit, strat) in NZ_CRITS
        t = nz_src(cfg; criterion = crit, strategy = strat, normalized = true)
        f = nz_src(cfg; criterion = crit, strategy = strat, normalized = false)
        @test maxabsdiff(t.evs, dense) <= EXACT_ATOL && maxabsdiff(f.evs, dense) <= EXACT_ATOL
        @test maximum(abs, t.discw) <= 1e-12
        @test same_but_values(t, f)
      end
    end
  end

  # -- pauliprop_circuit_dynamics on a CAMPS state ----------------------------------------------

  @testset "pauliprop_circuit_dynamics (CAMPS state): normalized divides by ⟨ψ|ψ⟩" begin
    let
      cfg = nz_cfgs()[1]                           # TR6
      ψs, s0, = campssrc_circuit_dynamics(cfg.ψ0, cfg.g, cfg.ϕ, cfg.thl, cfg.O; layer_ends = cfg.le,
                                          χmax = 2, normalized = false)
      nsq = norm(ψs)^2
      @test nsq < 0.9 && 0 < s0 < cfg.le[end]      # premises: not normalised, PP records something
      frame0, ev0 = frame_dagger(ψs), state_expectation(ψs, cfg.O)
      big = typemax(Int)
      run(out...; kw...) = pauliprop_circuit_dynamics(ψs, s0, cfg.g, cfg.ϕ, 0.0, big, cfg.O, out...;
                                                      layer_ends = cfg.le, track = true, kw...)
      a, b, c = run(), run(; normalized = false), run(; normalized = true)
      @test a == b                                  # the default is false, bitwise
      @test c[1] == a[1] && c[3:end] == a[3:end]    # only the values change
      @test length(c[2]) == length(a[2]) >= 1
      @test all(isapprox(x, y / nsq; rtol = 1e-12, atol = 1e-14) for (x, y) in zip(c[2], a[2]))
      @test maxabsdiff(a[2], a[2] ./ nsq) > 1e-2    # premise: dividing shows
      # PP does not change the state
      @test frame_dagger(ψs) == frame0 && state_expectation(ψs, cfg.O) == ev0 && norm(ψs)^2 == nsq
      # Without track, and the output file: written = returned, the rest the same
      mktempdir() do dir
        for v in (true, false)
          i, evs = pauliprop_circuit_dynamics(ψs, s0, cfg.g, cfg.ϕ, 0.0, big, cfg.O, joinpath(dir, "$v.txt");
                                              layer_ends = cfg.le, normalized = v)
          @test i == a[1] && evs == (v ? c[2] : a[2])
          @test maxabsdiff(last.(nz_file(joinpath(dir, "$v.txt"))[1]), evs) <= 1e-12
        end
        @test nz_file(joinpath(dir, "true.txt"))[2] == nz_file(joinpath(dir, "false.txt"))[2]
        @test first.(nz_file(joinpath(dir, "true.txt"))[1]) == first.(nz_file(joinpath(dir, "false.txt"))[1])
      end
    end
  end

  # -- campssrcpp_circuit_dynamics --------------------------------------------------------------

  # Reference: the CAMPS part by the reference loop (χmax = χ), then the tested PP driver from
  # its state, unnormalised, divided by ⟨ψ_switch|ψ_switch⟩ if `normalized` (exact PP: thl = 0).
  function nz_srcpp_ref(cfg, χ; normalized, criterion, strategy, hardcap)
    r = hardcap_reference(cfg.ψ0, cfg.g, cfg.ϕ, cfg.thl, cfg.O; χmax = χ, criterion, strategy,
                          layer_ends = cfg.le, hardcap, normalized)
    s, evs_p, nterms, avgweights, avgcoeffs = pauliprop_circuit_dynamics(r.ψ, r.s, cfg.g, cfg.ϕ, 0.0,
      typemax(Int), cfg.O; layer_ends = cfg.le, track = true)
    normalized && (evs_p = evs_p ./ norm(r.ψ)^2)
    return (evs = Float64.([r.evs; evs_p]), s, bonddims = r.bonddims, nterms, avgweights, avgcoeffs,
            s_switch = r.s, discw = r.discw, stop = r.stop, ψ = r.ψ)
  end
  function nz_srcpp(cfg, χ, out...; kw...)
    r = campssrcpp_circuit_dynamics(cfg.ψ0, χ, cfg.thl, 0.0, typemax(Int), cfg.g, cfg.ϕ, cfg.O, out...;
                                    layer_ends = cfg.le, track = true, kw...)
    @test length(r) == 8
    evs, s, bonddims, nterms, avgweights, avgcoeffs, s_switch, discw = r
    return (; evs, s, bonddims, nterms, avgweights, avgcoeffs, s_switch, discw)
  end
  same_srcpp_nz(a, b) = a.s == b.s && a.s_switch == b.s_switch && a.bonddims == b.bonddims &&
    a.nterms == b.nterms && maxabsdiff(a.evs, b.evs) <= 1e-12 && maxabsdiff(a.discw, b.discw) <= 1e-12 &&
    maxabsdiff(a.avgweights, b.avgweights) <= 1e-12 && maxabsdiff(a.avgcoeffs, b.avgcoeffs) <= 1e-12
  "Everything but the values equal (bitwise)."
  srcpp_same_but_values(a, b) = a.s == b.s && a.s_switch == b.s_switch && a.bonddims == b.bonddims &&
    a.nterms == b.nterms && a.avgweights == b.avgweights && a.avgcoeffs == b.avgcoeffs && a.discw == b.discw

  @testset "campssrcpp: both parts normalised (TR6)" begin
    let
      cfg = nz_cfgs()[1]
      M = length(cfg.g)
      seen = Dict("PP part changes" => false, "campssrc part changes" => false, "switch inside a layer" => false)
      for (crit, strat) in NZ_CRITS, χ in (2, 4, 8), hc in (false, true)
        kws = (criterion = crit, strategy = strat, hardcap = hc)
        t = nz_srcpp(cfg, χ; kws..., normalized = true)
        f = nz_srcpp(cfg, χ; kws..., normalized = false)
        d = nz_srcpp(cfg, χ; kws...)
        rt = nz_srcpp_ref(cfg, χ; kws..., normalized = true)
        rf = nz_srcpp_ref(cfg, χ; kws..., normalized = false)
        @test same_srcpp_nz(t, rt)
        @test same_srcpp_nz(f, rf)
        @test d == t                                 # the default is true
        @test srcpp_same_but_values(t, f)            # only the values change
        # discw: campssrc's (χmax = χ), one per bond dimension; none for a stop inside a layer
        c = campssrc_circuit_dynamics(cfg.ψ0, cfg.g, cfg.ϕ, cfg.thl, cfg.O; layer_ends = cfg.le, track = true,
                                      χmax = χ, criterion = crit, strategy = strat, hardcap = hc)
        @test t.discw == c[5] && t.bonddims == c[4]
        @test length(t.discw) == length(t.bonddims) == count(<=(t.s_switch), cfg.le) + 1
        nc = length(t.bonddims)                      # campssrc's values: t = 0 and its record points
        if t.s_switch < M
          seen["PP part changes"] |= maxabsdiff(t.evs[nc+1:end], f.evs[nc+1:end]) > 1e-2
          seen["switch inside a layer"] |= rt.stop == :mid
        end
        seen["campssrc part changes"] |= maxabsdiff(t.evs[1:nc], f.evs[1:nc]) > 1e-2
      end
      for (k, v) in seen
        @test v
        v || println("premise not met: ", k)
      end
    end
  end

  @testset "campssrcpp: output file, stop lines, return without track" begin
    let
      cfg = nz_cfgs()[1]
      for (χ, hc) in ((2, false), (2, true))
        mktempdir() do dir
          runs = Dict(v => nz_srcpp(cfg, χ, joinpath(dir, "$v.txt"); hardcap = hc, normalized = v) for v in (true, false))
          files = Dict(v => nz_file(joinpath(dir, "$v.txt")) for v in (true, false))
          @test runs[true].s_switch < length(cfg.g)          # premise: both parts write
          for v in (true, false)
            @test maxabsdiff(last.(files[v][1]), runs[v].evs) <= 1e-12
            evs, s = campssrcpp_circuit_dynamics(cfg.ψ0, χ, cfg.thl, 0.0, typemax(Int), cfg.g, cfg.ϕ, cfg.O;
                                                 layer_ends = cfg.le, hardcap = hc, normalized = v)
            @test s == runs[v].s && evs == runs[v].evs
          end
          @test first.(files[true][1]) == first.(files[false][1])
          @test files[true][2] == files[false][2]
          @test any(startswith(l, "# Pauli prop. stopped at gate") for l in files[true][2])
        end
      end
    end
  end

  # campssrcpp with the hard cap on a run flagged as truncated (TR8, χ = 8): the reference
  # with the PP part at N = 8 is slow with exact PP, so only the CAMPS part and the PP
  # hand-over are compared here: values up to the switch, w, bond dimensions, s_switch.
  @testset "campssrcpp: hard cap on a truncated run (TR8), CAMPS part" begin
    let
      cfg = nz_cfgs()[2]
      for v in (true, false)
        r = hardcap_reference(cfg.ψ0, cfg.g, cfg.ϕ, cfg.thl, cfg.O; χmax = 8, criterion = :entangle,
                              strategy = :brickwork, layer_ends = cfg.le, normalized = v)
        @test r.flagged >= 1                       # premise (TestHardCap.jl)
        got = nz_srcpp(cfg, 8; criterion = :entangle, strategy = :brickwork, hardcap = true, normalized = v)
        nc = length(r.bonddims)
        @test got.s_switch == r.s && got.bonddims == r.bonddims
        @test maxabsdiff(got.evs[1:nc], r.evs) <= 1e-12 && maxabsdiff(got.discw, r.discw) <= 1e-12
        @test got.s_switch < length(cfg.g)          # premise: PP runs
        # PP's first value: the unnormalised one on ψ_switch (PP alone up to that layer end),
        # divided by ⟨ψ_switch|ψ_switch⟩ if normalised
        e = cfg.le[findfirst(>(r.s), cfg.le)]
        _, evp = pauliprop_circuit_dynamics(r.ψ, r.s, cfg.g[1:e], cfg.ϕ[1:e], 0.0, typemax(Int), cfg.O;
                                            layer_ends = [e])
        @test length(evp) == 1
        @test isapprox(got.evs[nc+1], evp[1] / (v ? norm(r.ψ)^2 : 1); rtol = 1e-10, atol = 1e-12)
      end
    end
  end

  # -- Refusals and drivers without the keyword -------------------------------------------------

  @testset "refusals: a `normalized` that is not a Bool" begin
    let
      cfg = nz_cfgs()[1]
      big = typemax(Int)
      mktempdir() do dir
        p = joinpath(dir, "out.txt")
        write(p, "# header\n")
        for bad in (1, 0, 1.0, nothing, missing, Symbol("true"), "true")
          @test_throws ArgumentError campssrc_circuit_dynamics(cfg.ψ0, cfg.g, cfg.ϕ, cfg.thl, cfg.O;
            layer_ends = cfg.le, normalized = bad)
          @test_throws ArgumentError campssrc_circuit_dynamics(cfg.ψ0, cfg.g, cfg.ϕ, cfg.thl, cfg.O, p;
            layer_ends = cfg.le, normalized = bad)
          @test_throws ArgumentError campssrcpp_circuit_dynamics(cfg.ψ0, 2, cfg.thl, 0.0, big, cfg.g, cfg.ϕ, cfg.O;
            layer_ends = cfg.le, normalized = bad)
          @test_throws ArgumentError campssrcpp_circuit_dynamics(cfg.ψ0, 2, cfg.thl, 0.0, big, cfg.g, cfg.ϕ, cfg.O, p;
            layer_ends = cfg.le, normalized = bad)
          @test_throws ArgumentError pauliprop_circuit_dynamics(cfg.ψ0, 3, cfg.g, cfg.ϕ, 0.0, big, cfg.O;
            layer_ends = cfg.le, normalized = bad)
          @test_throws ArgumentError pauliprop_circuit_dynamics(cfg.ψ0, 3, cfg.g, cfg.ϕ, 0.0, big, cfg.O, p;
            layer_ends = cfg.le, normalized = bad)
        end
        @test read(p, String) == "# header\n"      # nothing written before the refusals
      end
    end
  end

  @testset "drivers without `normalized`" begin
    # §2: camps, campspp and mps have no keyword, nor the `onebitinds` PP method
    @test !hasmethod(camps_circuit_dynamics, Tuple{mt.QubitCAMPS, Vector, Vector, Int, pp.PauliSum}, (:normalized,))
    @test !hasmethod(camps_circuit_dynamics, Tuple{mt.QubitCAMPS, Vector, Vector, Int, pp.PauliSum, Nothing},
                     (:normalized,))
    @test !hasmethod(campspp_circuit_dynamics, Tuple{mt.QubitCAMPS, Int, Float64, Int, Vector, Vector, pp.PauliSum},
                     (:normalized,))
    @test !hasmethod(mps_circuit_dynamics, Tuple{MPS, Vector, Vector, Float64, pp.PauliSum, Nothing}, (:normalized,))
    @test !hasmethod(pauliprop_circuit_dynamics, Tuple{Vector{Int}, Vector, Vector, Float64, Int, pp.PauliSum},
                     (:normalized,))
    @test !hasmethod(pauliprop_circuit_dynamics, Tuple{Vector{Int}, Vector, Vector, Float64, Int, pp.PauliSum, Nothing},
                     (:normalized,))
    # Negative: the check sees a keyword where there is one (once the code exists)
    let
      @test hasmethod(campssrc_circuit_dynamics, Tuple{mt.QubitCAMPS, Vector, Vector, Float64, pp.PauliSum, Nothing},
                      (:normalized,))
    end
  end
end
