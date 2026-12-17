import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.Calculus.LocalExtr.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! D can distinguish (outside, B, D) on the neutral fork. The entropy test
is along any affine unit increase of B+D. The two fixed readings are the
probability of arrival at D and the mean count of the receiving observer.
The matrix bounds and release probabilities are checked in fork_bounds.py. -/

namespace ReciprocalSeamV5.Fork

open Real
open scoped Topology

noncomputable def h (a b c : ℝ) : ℝ := -(a * log a + b * log b + c * log c)

noncomputable def entropy (u v t : ℝ) : ℝ :=
  h (1/2 + t * (-1)) (1/4 + t*u) (1/4 + t*v)

private theorem term (p u : ℝ) (hp : 0 < p) :
    HasDerivAt (fun t : ℝ => (p+t*u)*log (p+t*u)) (u * (log p + 1)) 0 := by
  have h : HasDerivAt (fun t : ℝ => p + t*u) u 0 := by
    convert (hasDerivAt_const (0:ℝ) p).add ((hasDerivAt_id (0:ℝ)).mul_const u) using 1
    simp
  convert h.mul (h.log (by simpa using hp.ne')) using 1
  simp only [zero_mul, add_zero]
  field_simp

theorem source (u v : ℝ) (hu : u + v = 1) :
    HasDerivAt (entropy u v) (log 2) 0 := by
  have ratio : log 2 = log (1/2) - log (1/4) := by
    rw [← log_div (by norm_num) (by norm_num)]
    norm_num
  convert (((term (1/2) (-1) (by norm_num)).add
    (term (1/4) u (by norm_num))).add (term (1/4) v (by norm_num))).neg using 1
  rw [ratio]
  linear_combination (log (1/4) + 1) * hu

/-- A two-sided, equal-reading family falsifies a saturated volume-only bound
if both volume and area are obtained solely from the two unchanged readings.
The functions extracting those two quantities need no regularity. -/
theorem missing_comparison (u v η : ℝ) (hu : u + v = 1)
    (read : ℝ → ℝ × ℝ) (vol area : ℝ × ℝ → ℝ) (ceiling : ℝ → ℝ)
    (fixed : ∀ᶠ t in 𝓝 (0 : ℝ), read t = read 0)
    (sat : entropy u v 0 + η * area (read 0) = ceiling (vol (read 0))) :
    ¬ (∀ᶠ t in 𝓝 (0 : ℝ), entropy u v t + η * area (read t) ≤ ceiling (vol (read t))) := by
  intro bound
  have maximum : IsLocalMax (entropy u v) 0 := by
    exact (fixed.and bound).mono fun t ⟨ht, hb⟩ => by
      rw [ht, ← sat] at hb
      exact le_of_add_le_add_right hb
  exact (log_pos (by norm_num : (1:ℝ) < 2)).ne'
    (maximum.hasDerivAt_eq_zero (source u v hu))

/-- The extra report is the joint event (D, second visit). At fixed readings
r is its response per unit inside fraction. k is independently measured
area change per unit event frequency, on a fixed-volume comparison. -/
theorem area_requirement (r k η : ℝ) (hr : r ≠ 0) :
    log 2 + η * (k*r) = 0 ↔ η*k = -log 2 / r := by
  rw [eq_div_iff hr, mul_assoc]
  constructor <;> intro h <;> linarith

/-- No detector resolving only the two averages can recover a changing
source, but an affine measurement with nonzero slope on that line can. -/
theorem third_reading (x y b r : ℝ) (hr : r ≠ 0) (hb : y = b + r * x) :
    (y - b) / r = x := by
  rw [div_eq_iff hr, hb]
  ring

assert_no_sorry source
assert_no_sorry missing_comparison
assert_no_sorry area_requirement
assert_no_sorry third_reading

/-- At the first BD and AC visits the unequal-pair frequencies are the
normalized incoming exchange terms. The four inputs are distinguished
by separate primary tapes. -/
noncomputable def bd (p a b c d : ℝ) : ℝ :=
  ((1-p)/2+p^2)*a + (1+p)/2*b + p^2*c + d

noncomputable def ac (p a b c d : ℝ) : ℝ :=
  ((1-p)/2+p*(1-p))*a + (1+p)/2*b + c + p*(1-p)*d

/-- Changes from any reference with the same total probability. -/
theorem action_change (p a b c d : ℝ) (h : a+b+c+d = 0) :
    (1-p+2*p^2)*bd p a b c d + (1-p)*ac p a b c d =
      p*(1-p)*(1+2*p^2)*(b+d) := by
  unfold bd ac
  linear_combination ((1-p+2*p^2)*p^2 + (1-p)) * h

theorem weights_positive (p : ℝ) (hp : 0 < p) (hl : p < 1) :
    0 < 1-p+2*p^2 ∧ 0 < 1-p ∧ 0 < p*(1-p)*(1+2*p^2) := by
  have hs := sub_pos.mpr hl
  exact ⟨by positivity, hs, by positivity⟩

/-- On the change (+1,+1,-1,-1) both arms and the source stay fixed. -/
theorem middle (p r x y : ℝ) (hl : p < 1)
    (h : r * (1+1-p-p) + x*bd p 1 1 (-1) (-1) + y*ac p 1 1 (-1) (-1) = 0) :
    r = 0 := by
  unfold bd ac at h
  apply (mul_eq_zero.mp (show r * (2*(1-p)) = 0 by linear_combination h)).resolve_right
  linarith

assert_no_sorry action_change
assert_no_sorry weights_positive
assert_no_sorry middle

end ReciprocalSeamV5.Fork
