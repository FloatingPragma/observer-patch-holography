import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace OPH.ReciprocalSeam.ChargedReader

/-- A native hop which changes oriented flux by q has a calculable energy
shift. Equal load does not remove its electrical response. -/
theorem flux_price (E q : ℝ) : (E+q)^2/2 - E^2/2 = E*q+q^2/2 := by ring

/-- Weighting the material guide by the normalized source amplitudes leaves
the electrically visible guide probability unchanged on a product sector. -/
theorem marginal (a b x : ℂ) (prob : Complex.normSq a + Complex.normSq b = 1) :
    Complex.normSq (a*x) + Complex.normSq (b*x) = Complex.normSq x := by
  rw [map_mul, map_mul, ← add_mul, prob, one_mul]

/-- Opposite relative signs keep both sharp endpoint weights but reverse
the signed coherence read by the current analyser. -/
theorem endpoint_and_current (x y : ℂ) :
    Complex.normSq (-x) = Complex.normSq x ∧
    (star (-x) * y).im = -(star x * y).im := by simp

/-- Every reading of an electric pointer that depends only on the final
location distribution has the same mean on the two current controls. -/
theorem pointer_means (outer step p : ℝ) :
    (1-p)*outer+p*(outer+step) = outer+p*step := by ring

assert_no_sorry flux_price
assert_no_sorry marginal
assert_no_sorry endpoint_and_current
assert_no_sorry pointer_means

end OPH.ReciprocalSeam.ChargedReader
