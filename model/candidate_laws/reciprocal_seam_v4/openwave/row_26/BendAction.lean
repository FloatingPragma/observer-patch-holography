import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Scalar components of the link impulse and a three-visit local test.
The exchange transfer and measured currents are inputs. Check in RER Lean with
lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/BendAction.lean -/

namespace ReciprocalSeam.BendAction

def vertex (q previous current : ℝ) : ℝ := q - previous - current

/-- When the link is now inactive, the preceding active rate p was common. -/
theorem inactive (qL qR p l r : ℝ) :
    (qL - l) - (qR - r) - 0 = vertex qL p l - vertex qR p r := by
  unfold vertex
  ring

/-- When the link becomes active the preceding transfer exchanged q minus p. -/
theorem active {qL qR qL' qR' l r : ℝ} (p : ℝ)
    (left : qL' - l = qR - r) (right : qR' - r = qL - l) :
    0 - ((qL - l) - (qR - r)) = vertex qL' l p - vertex qR' r p := by
  unfold vertex
  linarith

/-- After temporal summation by parts, each midpoint shift Y cancels.
The remaining terms are the two end contributions on this link. -/
theorem impulse {j prev l r : ℝ} (d Y xL xR : ℝ) (balance : j - prev = l - r) :
    (d*j - d*prev)*Y - d*(l*(Y-xL) + r*(xR-Y)) = d*l*xL - d*r*xR := by
  rw [← mul_sub, balance]
  ring

/-- With matching endpoint reports, a local rule can mask a three-visit
alternating discrepancy only at the price of this much residual. -/
theorem local_bound {m n f g : ℕ → ℝ} {e : ℝ}
    (entry : m 0 = n 0) (exit : m 3 = n 3)
    (plus : ∀ i < 3, |m i + m (i+1) - f i| ≤ e)
    (minus : ∀ i < 3, |n i + n (i+1) - g i| ≤ e) :
    |(f 0 - g 0) - (f 1 - g 1) + (f 2 - g 2)| ≤ 6*e := by
  have a := abs_le.mp (plus 0 (by decide))
  have b := abs_le.mp (plus 1 (by decide))
  have c := abs_le.mp (plus 2 (by decide))
  have u := abs_le.mp (minus 0 (by decide))
  have v := abs_le.mp (minus 1 (by decide))
  have w := abs_le.mp (minus 2 (by decide))
  apply abs_le.mpr
  constructor <;> linarith

assert_no_sorry inactive
assert_no_sorry active
assert_no_sorry impulse
assert_no_sorry local_bound

end ReciprocalSeam.BendAction
