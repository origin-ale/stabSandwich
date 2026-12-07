# The hard cap of `campssrc_circuit_dynamics` (test/CONVENTIONS.md §2 "Hard cap", spec of
# 2026-12-04), rebuilt gate by gate from the spec and public pieces only: the truncating
# `apply!(ψ, P, ϕ, thl)`, the layer-end disentangler as the spec defines it
# (`sweep_disentangler(criterion, strategy, N; min_diff = 6)`, as `layer_end_disentangle!` in
# TestTimeEvolution.jl), `DisentangleCAMPS.bonddim` and `MagicTensors.expectation`. Not from
# `campssrc_circuit_dynamics`. Shared by CampsPP/test/TestHardCap.jl and test/TestKimScript.jl.
#
# Spec, per gate i (hardcap = true, integer χmax):
#   apply the gate; set the truncation flag if norm² < (1 − thl)·norm²(t = 0);
#   record point: record ⟨O⟩; unless flagged, run the layer-end disentangler once; record the
#     bond dimension (track); stop if it is ≥ χmax;
#   otherwise: if the bond dimension is ≥ χmax, run the disentangler once unless flagged; stop
#     after this gate if it is still ≥ χmax (nothing recorded for it).
# With hardcap = false only the record-point branch exists (the spec's campssrc with χmax).
#
# `variant` gives wrong rules, used only to show that the test configurations tell them from
# the spec's (non-vacuity; plan step 4 mutants): :strict (> instead of ≥ in the mid-layer
# check), :nodisentangle (stop without disentangling first), :soft (disentangle, never stop
# mid-layer), :atrecords (also run the hard-cap disentangler at record points, so twice
# there), :noflag (mid-layer disentangler ignores the truncation flag), :before (check before
# the gate instead of after it), :nonclifford (check only after non-Clifford gates),
# :neverflag (the truncation flag is never set: what a driver that renormalised its state in
# place would do; normalised-values step).
#
# Normalised values (§2 "Normalised values", 2026-12-07): with `normalized = true` each value
# is ⟨ψ|O|ψ⟩/⟨ψ|ψ⟩ (computed here as ⟨ψ|O|ψ⟩ divided by norm(ψ)², not with the
# `normalized` keyword of `expectation`), and `discw` holds w = 1 − ⟨ψ|ψ⟩/⟨ψ(0)|ψ(0)⟩ on the
# state each value is evaluated on (t = 0 and each record point, before the disentangler).
# The default is the drivers' (§2: campssrc and campssrcpp normalise by default).

import MagicTensors
import QuantumClifford
import LinearAlgebra
using CampsPP, CampsPP.DisentangleCAMPS

"Is ϕ a Clifford angle under the default rule of §2 (|ϕ − mπ/4| ≤ 1e-10 for the nearest m)?"
hc_isclifford(ϕ) = abs(ϕ - round(ϕ / (π / 4)) * (π / 4)) <= 1e-10

"""
`hardcap_reference(ψ0, gates, phases, thl, O; χmax, criterion = :entangle,
strategy = :brickwork, layer_ends = nothing, hardcap = true, variant = :spec,
normalized = true)`

The spec's campssrc run with the hard cap, on a copy of the QubitCAMPS ψ0 (`gates` are
`pp.PauliRotation`s, phases in the exp(iϕP) convention, `O` a `pp.PauliSum`). Returns a
NamedTuple: `ψ` (the final state), `s` (the last gate applied), `evs` (real ⟨O⟩ at t = 0 and
each record point reached; divided by ⟨ψ|ψ⟩ if `normalized`), `discw` (the discarded weight
at the same points), `bonddims` (t = 0 and each record point, after the disentangler),
`stop` (:end, :record or :mid), and counts of what happened at the mid-layer checks:
`fired` (bond dimension ≥ χmax after a gate that is not a record point), `rescued` (the
disentangler brought it below χmax and the run went on), `flagged` (fired while flagged as
truncated, so no disentangler), `equal` (fired with bond dimension exactly χmax), and
`disentangled` (mid-layer disentangler calls).
"""
function hardcap_reference(ψ0, gates, phases, thl, O; χmax, criterion = :entangle,
                           strategy = :brickwork, layer_ends = nothing, hardcap = true,
                           variant = :spec, normalized = true)
  χmax = something(χmax, typemax(Int))     # nothing: no budget (hardcap = false only)
  ψ = deepcopy(ψ0)
  N = MagicTensors.nsites(ψ)
  M = length(gates)
  isrec = falses(M)
  for i in (layer_ends === nothing ? (1:M) : layer_ends)
    isrec[i] = true
  end
  bd() = CampsPP.DisentangleCAMPS.bonddim(ψ)
  de!() = MagicTensors.disentangle!(sweep_disentangler(criterion, strategy, N; min_diff = 6), ψ)
  norm0_sq = LinearAlgebra.norm(ψ)^2
  ev() = real(MagicTensors.expectation(ψ, O)) / (normalized ? LinearAlgebra.norm(ψ)^2 : 1)
  dw() = 1 - LinearAlgebra.norm(ψ)^2 / norm0_sq
  truncated = false
  evs = Float64[ev()]
  discw = Float64[dw()]
  bonddims = Int[bd()]
  fired = rescued = flagged = equal = disentangled = 0
  stop = :end
  s = 0
  "The mid-layer check on the current state; true = stop."
  function midcheck!()
    bd() >= χmax || return false
    variant == :strict && bd() == χmax && return false
    fired += 1
    equal += bd() == χmax
    if variant == :nodisentangle
      return true
    elseif !truncated || variant == :noflag
      de!()
      disentangled += 1
    else
      flagged += 1
    end
    variant == :soft && return false
    bd() >= χmax && return true
    rescued += 1
    return false
  end
  for i in 1:M
    if hardcap && variant == :before && !isrec[i] && midcheck!()
      stop = :mid
      break
    end
    s = i
    QuantumClifford.apply!(ψ, QuantumClifford.PauliOperator(getpauli(gates[i], N)), phases[i], thl)
    truncated |= variant != :neverflag && LinearAlgebra.norm(ψ)^2 < norm0_sq * (1 - thl)
    if isrec[i]
      push!(evs, ev())
      push!(discw, dw())
      truncated || de!()
      hardcap && variant == :atrecords && bd() >= χmax && !truncated && de!()
      push!(bonddims, bd())
      if bd() >= χmax
        stop = :record
        break
      end
    elseif hardcap && variant != :before && !(variant == :nonclifford && hc_isclifford(phases[i]))
      if midcheck!()
        stop = :mid
        break
      end
    end
  end
  return (; ψ, s, evs, discw, bonddims, stop, fired, rescued, flagged, equal, disentangled)
end
