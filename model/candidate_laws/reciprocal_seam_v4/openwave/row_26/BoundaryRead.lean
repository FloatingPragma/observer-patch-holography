import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Scalar consequences of the B,A,B end measurements. The conditional
channel gains and the constant joint success probability 1/9 are inputs. -/

namespace ReciprocalSeam.BoundaryRead

/-- Match rates u,v,w conditional on the two heralds. The comparisons are
the central link and the left and right links after the isolated central turn. -/
def Readings (u v w c l r : ℝ) : Prop :=
  u-1/3 = -(c-1/3)/32 ∧ v-1/3 = -(l-1/3)/8 ∧ w-1/3 = -(r-1/3)/8

theorem inverse {u v w c l r : ℝ} :
    Readings u v w c l r ↔ c = 11-32*u ∧ l = 3-8*v ∧ r = 3-8*w := by
  unfold Readings
  constructor <;> rintro ⟨a,b,d⟩ <;> refine ⟨?_,?_,?_⟩ <;> linarith

noncomputable def pooled (u v w : ℝ) : ℝ := (4*u + v + w)/6

theorem pair {u v w c l r : ℝ} (obs : Readings u v w c l r) :
    2*(c+l+r) = 34 - 96*pooled u v w := by
  obtain ⟨a,b,d⟩ := inverse.mp obs
  unfold pooled
  linarith

/-- Error in a single estimate from the three conditional frequencies. -/
theorem accuracy {u v w c l r U V W ε : ℝ} (obs : Readings u v w c l r)
    (hu : |U-u| ≤ ε) (hv : |V-v| ≤ ε) (hw : |W-w| ≤ ε) :
    |(34 - 96*pooled U V W) - 2*(c+l+r)| ≤ 96*ε := by
  obtain ⟨ul,uu⟩ := abs_le.mp hu
  obtain ⟨vl,vu⟩ := abs_le.mp hv
  obtain ⟨wl,wu⟩ := abs_le.mp hw
  rw [pair obs]
  unfold pooled
  apply abs_le.mpr
  constructor <;> linarith

/-- Subtract the tracial reference. L is the common entropy derivative
factor ln 2. The full boundary entropy retains the success weight 1/9. -/
theorem balance {u v w c l r L H' E' : ℝ} (obs : Readings u v w c l r)
    (inside : H' = L*(9/2)/2400 * (2*(c+l+r)-2))
    (boundary : E' = L*(pooled u v w - 1/3)/9) :
    H' + 81/50 * E' = 0 := by
  rw [inside, boundary, pair obs]
  ring

/-- A normalized lottery balancing all three independent contrasts fixes
both its positive weights and a common gain. Cancel ln 2 first. -/
theorem unique {a b d gain : ℝ} (norm : a+b+d = 1)
    (calibrated : ∀ x y z : ℝ,
      (9/2)/2400 * (2*(x+y+z)) + gain * (-a*x/32 - b*y/8 - d*z/8)/9 = 0) :
    a = 4/6 ∧ b = 1/6 ∧ d = 1/6 ∧ gain = 81/50 := by
  have hg : gain = 81/50 := by
    linarith only [calibrated 1 0 0, calibrated 0 1 0, calibrated 0 0 1,
      congrArg (fun t => gain*t) norm]
  rw [hg] at calibrated
  refine ⟨?_,?_,?_,hg⟩
  · linarith only [calibrated 1 0 0]
  · linarith only [calibrated 0 1 0]
  · linarith only [calibrated 0 0 1]

assert_no_sorry inverse
assert_no_sorry pair
assert_no_sorry accuracy
assert_no_sorry balance
assert_no_sorry unique

end ReciprocalSeam.BoundaryRead
