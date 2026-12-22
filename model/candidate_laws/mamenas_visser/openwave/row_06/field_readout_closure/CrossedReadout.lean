import Mathlib.Tactic.NoncommRing

namespace OPH.MamenasVisser.CollectiveReadout

/- For the actual sharp SWAP read use f = F and p = (I ± F)/2.
   Its two positive and negative branch equations follow from F² = I.
   The identities apply to arbitrary density operators x, including coherences. -/

theorem even_branch {R : Type*} [Ring R] (f p x : R)
    (left : p * f = p) (right : f * p = p) :
    p * (f * x * f) * p = p * x * p := by
  calc
    _ = (p * f) * x * (f * p) := by noncomm_ring
    _ = _ := by rw [left, right]

theorem odd_branch {R : Type*} [Ring R] (f p x : R)
    (left : p * f = -p) (right : f * p = -p) :
    p * (f * x * f) * p = p * x * p := by
  calc
    _ = (p * f) * x * (f * p) := by noncomm_ring
    _ = _ := by rw [left, right]; noncomm_ring

/-- A common recorded follow-up on either sign preserves equality of the two outputs. -/
theorem future_readout {R T : Type*} [Ring R] (f even odd x : R)
    (el : even * f = even) (er : f * even = even)
    (ol : odd * f = -odd) (or' : f * odd = -odd) (read : R × R → T) :
    read (even * (f * x * f) * even, odd * (f * x * f) * odd) =
    read (even * x * even, odd * x * odd) := by
  rw [even_branch f even x el er, odd_branch f odd x ol or']

end OPH.MamenasVisser.CollectiveReadout
