import Mathlib

namespace ReciprocalSeam.CompensatedReference

/-- Charge is expressed in electron-charge units. Both preparations include the reference. -/
def offset (scale n q : ℚ) : ℚ := scale * (n + 2*q)

theorem fixed_sector (scale na nb qa qb : ℚ) (hn : na = nb) (hq : qa = qb) :
    offset scale na qa = offset scale nb qb := by simp [hn,hq]

theorem anchored_shifts (scale : ℚ) :
    offset scale 0 0 = 0 ∧ offset scale 2 (-1) = 0 ∧
    offset scale 1 0 = scale ∧ offset scale 1 (-1) = -scale ∧
    offset scale 1 (1/3) = 5 * scale / 3 := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> unfold offset <;> ring

/-- The one-colour words agree in the same sector. The anchored double/vacant
and the upper/lower words agree at two sites. At four sites (U,U,U,U) and
(R,G,B,D) agree in total load and charge. These constraints apply to an
additive shift invisible on *every* word in each joint sector. -/
theorem four_site_unique (r g b u d : ℚ) (hr : r = g) (hg : g = b)
    (hbirth : u + d = 0) (hfour : 4*u = r + g + b + d) :
    d = -u ∧ r = 5*u/3 ∧ g = 5*u/3 ∧ b = 5*u/3 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> linarith

/-- If independent energy balances identify the sum and the difference of
the same isolated rest energies, a second direct weighing is unnecessary. -/
theorem independent_sum_and_difference (p w upper lower gap : ℚ)
    (ledger : p - w = upper + lower) (turn : gap = lower - upper) :
    upper = (p - w - gap)/2 := by linarith

end ReciprocalSeam.CompensatedReference
