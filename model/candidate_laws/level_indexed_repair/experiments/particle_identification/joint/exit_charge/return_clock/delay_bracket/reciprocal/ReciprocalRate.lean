import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

namespace OPH.ReciprocalRate

/-- Both round trips fit in one actual receipt interval at the initiator.
The two answering stations' certified inner counts are m and p. If R bounds
each station's longest period divided by its shortest, their product bounds
the certified count product. Neither station's unit or origin is fixed. -/
theorem distortion {m p loM loP hiM hiP R : ℝ}
    (hm : 0 ≤ m) (hp : 0 ≤ p) (minM : 0 < loM) (minP : 0 < loP)
    (hR : 0 ≤ R) (forward : m * loM ≤ hiP) (reverse : p * loP ≤ hiM)
    (boundM : hiM ≤ R * loM) (boundP : hiP ≤ R * loP) :
    m * p ≤ R ^ 2 := by
  have h1 := mul_le_mul forward reverse (mul_nonneg hp minP.le)
    ((mul_nonneg hm minM.le).trans forward)
  have h2 := mul_le_mul boundP boundM ((mul_nonneg hp minP.le).trans reverse)
    (mul_nonneg hR minP.le)
  have h3 : (m * p) * (loM * loP) ≤ R ^ 2 * (loM * loP) := by
    nlinarith only [h1.trans h2]
  by_contra! h
  exact (not_lt_of_ge h3) (mul_lt_mul_of_pos_right h (mul_pos minM minP))

end OPH.ReciprocalRate
