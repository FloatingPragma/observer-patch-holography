import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The ten triangles and two magnetic faces on the measured patch.
These implications take the geometry, the common positive scale u = T Z,
and the measured cost inequalities as hypotheses. They determine no
absolute clock, area or vacuum curvature. -/

namespace ActionArea.Patch

/-- G = [[a,b],[b,c]] is the normalized Gram matrix.
Q = [[x,y],[y,z]] is the sum of weighted flux outer products.
Only the two diagonal signs used below are needed, and Q may be singular. -/
theorem trace_lower {a b c x y z : ℝ}
    (ha : 0 < a) (hz : 0 < z)
    (gram : 4 * (a*c - b^2) = 1) (flux : 0 ≤ x*z - y^2) :
    Real.sqrt (x*z - y^2) ≤ a*x + 2*b*y + c*z := by
  set r := Real.sqrt (x*z - y^2)
  have hr : r^2 = x*z - y^2 := Real.sq_sqrt flux
  have identity :
      4*(a*z)*(a*x + 2*b*y + c*z - r) =
        4*(a*y + b*z)^2 + (2*a*r - z)^2 := by
    calc
      _ = 4*(a*y + b*z)^2 + (2*a*r - z)^2
          + z^2*(4*(a*c - b^2) - 1) + 4*a^2*((x*z - y^2) - r^2) := by ring
      _ = _ := by rw [hr, gram]; ring
  have hp : 0 < 4*(a*z) := mul_pos (by norm_num) (mul_pos ha hz)
  apply sub_nonneg.mp
  apply nonneg_of_mul_nonneg_right _ hp
  rw [identity]
  exact add_nonneg (mul_nonneg (by norm_num) (sq_nonneg _)) (sq_nonneg _)

/-- The magnetic comparison 12 u H ≥ 1 removes the common action scale
from the electric cost. E counts traversed edges with multiplicity. -/
theorem eliminate {u H k E : ℝ}
    (hu : 0 < u) (hk : 0 ≤ k) (hE : 0 < E)
    (electric : k*u ≤ E/54) (magnetic : 1 ≤ 12*u*H) :
    54*k/(12*E) ≤ H := by
  have hH : 0 ≤ H := nonneg_of_mul_nonneg_right
    (zero_le_one.trans magnetic) (mul_pos (by norm_num) hu)
  apply (div_le_iff₀ (mul_pos (by norm_num) hE)).mpr
  linarith only [mul_le_mul_of_nonneg_right electric hH,
    mul_le_mul_of_nonneg_left magnetic hk]

/-- Two windings of weight two and eight spoke paths of weight one. -/
theorem patch_bound {u H : ℝ} (hu : 0 < u)
    (electric : (8*Real.sqrt 5 + 2*Real.sqrt 8)*u ≤ 50/54)
    (magnetic : 1 ≤ 12*u*H) :
    let floor := 54*(8*Real.sqrt 5 + 2*Real.sqrt 8)/(12*50)
    floor ≤ H ∧ 2119/1000 < floor ∧ (2048373 : ℝ)/1000000 < 2119/1000 := by
  have five : (223606 : ℝ)/100000 < Real.sqrt 5 :=
    Real.lt_sqrt_of_sq_lt (by norm_num)
  have eight : (282842 : ℝ)/100000 < Real.sqrt 8 :=
    Real.lt_sqrt_of_sq_lt (by norm_num)
  dsimp only
  refine ⟨eliminate hu (by linarith) (by norm_num) electric magnetic, ?_, by norm_num⟩
  linarith only [five, eight]

/-- Reweight the same windings by 5, the six short paths by 2, and
the two longer paths by 3. The new electric sum is a separate input. -/
theorem weighted_bound {u H : ℝ} (hu : 0 < u)
    (electric : (2*Real.sqrt 55 + 4*Real.sqrt 31 + 4*Real.sqrt 24)*u ≤ 120/54)
    (magnetic : 1 ≤ 12*u*H) :
    let floor := 54*(2*Real.sqrt 55 + 4*Real.sqrt 31 + 4*Real.sqrt 24)/(12*120)
    floor ≤ H ∧ 21262/10000 < floor := by
  have h55 : (741619 : ℝ)/100000 < Real.sqrt 55 :=
    Real.lt_sqrt_of_sq_lt (by norm_num)
  have h31 : (556776 : ℝ)/100000 < Real.sqrt 31 :=
    Real.lt_sqrt_of_sq_lt (by norm_num)
  have h24 : (489897 : ℝ)/100000 < Real.sqrt 24 :=
    Real.lt_sqrt_of_sq_lt (by norm_num)
  dsimp only
  refine ⟨eliminate hu (by linarith) (by norm_num) electric magnetic, ?_⟩
  linarith only [h55, h31, h24]

/-- Three tracks already exclude the widest measured interval, including
one percent errors in both the phases and the remote means. -/
theorem three_tracks {u H : ℝ} (hu : 0 < u)
    (electric : (2 + Real.sqrt 3)*u ≤ 10/54) (magnetic : 1 ≤ 12*u*H) :
    162/100 < H * (99/100) / (101/100)^2 := by
  have hs : (1732 : ℝ)/1000 < Real.sqrt 3 :=
    Real.lt_sqrt_of_sq_lt (by norm_num)
  have hb := eliminate (k := 2 + Real.sqrt 3) (E := 10)
    hu (by linarith) (by norm_num) electric magnetic
  apply (lt_div_iff₀ (by norm_num : (0 : ℝ) < (101/100)^2)).mpr
  linarith only [hs, hb]

assert_no_sorry three_tracks
assert_no_sorry trace_lower
assert_no_sorry eliminate
assert_no_sorry patch_bound
assert_no_sorry weighted_bound

end ActionArea.Patch
