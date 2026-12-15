import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Scalar consequences of the three spherical comparisons. The cap
identities and their physical hypotheses are stated in cap_force.md. -/

namespace ReciprocalSeam.CapForce

noncomputable section

/-- The slope removes the integrated proper energy. X is inverse lapse.
P denotes the area reading multiplied by X/(8π) after conversion to Z. -/
theorem intercept (x y K E eta P Q : ℝ) (h : y ≠ x)
    (hp : 4*eta*P = x*K-E) (hq : 4*eta*Q = y*K-E) :
    4*eta*((Q-P)/(y-x)) = K := by
  have hn : y-x ≠ 0 := sub_ne_zero.mpr h
  rw [← mul_div_assoc, div_eq_iff hn]
  linarith

/-- Division by the small difference of lapses can be avoided.
Here a, b are area radii and A, B are fixed-volume area derivatives. -/
theorem stable (L a b u v A B : ℝ)
    (hu : L^2 * (1-u^2) = a^2) (hv : L^2 * (1-v^2) = b^2) :
    (b^2-a^2)*(v*a*A-u*b*B) = L^2*(u-v)*(u+v)*(v*a*A-u*b*B) := by
  rw [← hu, ← hv]
  ring

/-- Consequence of the ordering of two adjacent radial means. -/
theorem middle (left centre right mu e f : ℝ)
    (lo : left ≤ centre) (hi : centre ≤ right)
    (el : mu-e ≤ left) (er : right ≤ mu+f) :
    mu-e ≤ centre ∧ centre ≤ mu+f ∧ right-left ≤ e+f := by
  exact ⟨el.trans lo, hi.trans er, by linarith⟩

/-- If a weighted list with positive weights lies below a common
bound and saturates it, each separate reading is equal to the bound.
Negate the samples and bound to handle the other side. -/
theorem saturate {ι : Type*} (s : Finset ι) (w m : ι → ℝ) (c : ℝ)
    (hw : ∀ i ∈ s, 0 < w i) (hm : ∀ i ∈ s, m i ≤ c)
    (sat : ∑ i ∈ s, w i * (c-m i) = 0) :
    ∀ i ∈ s, m i = c := by
  have hn : ∀ i ∈ s, 0 ≤ w i * (c-m i) :=
    fun i hi => mul_nonneg (hw i hi).le (sub_nonneg.mpr (hm i hi))
  intro i hi
  have z := (Finset.sum_eq_zero_iff_of_nonneg hn).mp sat i hi
  exact (sub_eq_zero.mp ((mul_eq_zero.mp z).resolve_left (hw i hi).ne')).symm

/-- Uniform control away from an outer boundary. If a fraction h of
one interval is at or below z, and the whole interval is at most its
terminal value c, its mean L is at most h z + (1-h)c. -/
theorem trimmed (mu e h z c L : ℝ) (hh : 0 < h)
    (hl : mu-e ≤ L) (hc : c ≤ mu+e) (h1 : h ≤ 1)
    (mean : L ≤ h*z+(1-h)*c) :
    mu-(2-h)*e/h ≤ z := by
  rw [sub_le_comm, le_div_iff₀ hh]
  have step := mul_le_mul_of_nonneg_left hc (sub_nonneg.mpr h1)
  linarith

/-- Initial areal-radius acceleration once the radial lapse response
is independently fixed and the exterior coefficient is constant. -/
theorem released (eta K mu r df acc : ℝ)
    (norm : 4*eta*mu = K) (radial : r^2*df = 2*mu)
    (proper : 2*acc = -df) :
    4*eta*r^2*acc = -K := by
  have p : r^2*acc = -mu := by
    have h := congrArg (fun x : ℝ => r^2*x) proper
    dsimp at h
    linarith
  rw [mul_assoc (4*eta), p, mul_neg, norm]

assert_no_sorry intercept
assert_no_sorry stable
assert_no_sorry middle
assert_no_sorry saturate
assert_no_sorry trimmed
assert_no_sorry released

end

end ReciprocalSeam.CapForce
