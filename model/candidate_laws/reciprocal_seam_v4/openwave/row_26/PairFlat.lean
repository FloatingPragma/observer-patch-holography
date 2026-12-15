import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.Calculus.LocalExtr.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite station readings. No sign restriction on the real weights.
The surveyed distances, calibration and product comparison are hypotheses. -/

open scoped InnerProductSpace Topology

namespace ReciprocalSeam.PairFlat

variable {ι E : Type*} [Fintype ι] [NormedAddCommGroup E] [InnerProductSpace ℝ E]

noncomputable def pair (D : ι → ι → ℝ) (u v : ι → ℝ) : ℝ :=
  ∑ i, ∑ j, u i * v j * D i j

noncomputable def corrected (D : ι → ι → ℝ) (u v : ι → ℝ) : ℝ :=
  pair D u v - pair D u u / 2 - pair D v v / 2

noncomputable def focus (X : ι → E) (u : ι → ℝ) : E := ∑ i, u i • X i

theorem symmetric {D : ι → ι → ℝ} (hd : ∀ i j, D i j = D j i)
    (u v : ι → ℝ) : pair D u v = pair D v u := by
  unfold pair
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro i _
  apply Finset.sum_congr rfl
  intro j _
  rw [hd j i, mul_comm (u j)]

theorem polarization {D : ι → ι → ℝ} (hd : ∀ i j, D i j = D j i)
    (u v : ι → ℝ) :
    corrected D u v = -pair D (u-v) (u-v) / 2 := by
  have h : pair D (u-v) (u-v) =
      pair D u u - pair D v u - (pair D u v - pair D v v) := by
    simp only [pair, Pi.sub_apply, sub_mul, mul_sub, Finset.sum_sub_distrib]
  rw [h, symmetric hd v u]
  unfold corrected
  ring

theorem zero_sum {D : ι → ι → ℝ} {X : ι → E}
    (survey : ∀ i j, D i j = ‖X i - X j‖ ^ 2) {u : ι → ℝ} (hu : ∑ i, u i = 0) :
    -pair D u u / 2 = ‖focus X u‖ ^ 2 := by
  rw [← real_inner_self_eq_norm_sq]
  unfold focus
  rw [inner_sum_smul_sum_smul_of_sum_eq_zero X hu X hu]
  simp only [pair, survey, sq]

/-- The identity holds even if both totals have the same nonunit value. -/
theorem range_eq {D : ι → ι → ℝ} {X : ι → E} (u v : ι → ℝ)
    (survey : ∀ i j, D i j = ‖X i - X j‖ ^ 2)
    (equal : ∑ i, u i = ∑ i, v i) :
    corrected D u v = ‖focus X u - focus X v‖ ^ 2 := by
  have sym : ∀ i j, D i j = D j i := by
    intro i j
    rw [survey, survey, norm_sub_rev]
  have h : ∑ i, (u-v) i = 0 := by
    simp only [Pi.sub_apply, Finset.sum_sub_distrib, equal, sub_self]
  rw [polarization sym, zero_sum survey h]
  simp only [focus, Pi.sub_apply, sub_smul, Finset.sum_sub_distrib]

/-- A chart on any regular region can use the focus coordinates directly. -/
theorem chart {D : ι → ι → ℝ} {X : ι → E} (w : E → ι → ℝ)
    (survey : ∀ i j, D i j = ‖X i - X j‖ ^ 2)
    (normalized : ∀ p, ∑ i, w p i = 1)
    (x y : E) (fx : focus X (w x) = x) (fy : focus X (w y) = y) :
    corrected D (w x) (w y) = ‖x-y‖ ^ 2 := by
  rw [range_eq _ _ survey ((normalized x).trans (normalized y).symm), fx, fy]

/-- If the reference contrast vanishes, a two-sided differentiable family
of squared Euclidean readings has zero contrast slope, in any dimension.
The realizing coordinates need not depend smoothly on the parameter. -/
theorem two_sided {D : ℝ → ι → ι → ℝ} {u : ι → ℝ} (hu : ∑ i, u i = 0)
    (survey : ∀ᶠ t in 𝓝 (0 : ℝ), ∃ X : ι → E, ∀ i j, D t i j = ‖X i - X j‖ ^ 2)
    (reference : pair (D 0) u u = 0) {r : ℝ}
    (slope : HasDerivAt (fun t => -pair (D t) u u / 2) r 0) :
    r = 0 := by
  have h : IsLocalMin (fun t => -pair (D t) u u / 2) 0 := by
    apply survey.mono
    intro t witness
    obtain ⟨X, hX⟩ := witness
    change -pair (D 0) u u / 2 ≤ -pair (D t) u u / 2
    rw [reference, neg_zero, zero_div, zero_sum hX hu]
    exact sq_nonneg _
  exact h.hasDerivAt_eq_zero slope

theorem pair_linear (D : ι → ι → ℝ) (u v z : ι → ℝ) (a b : ℝ) :
    pair D (a • u + b • v) z = a * pair D u z + b * pair D v z := by
  unfold pair
  simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, add_mul, Finset.sum_add_distrib,
    mul_assoc, Finset.mul_sum]

/-- Three launch weights on one affine line, including signed extrapolation. -/
theorem mixture {D : ι → ι → ℝ} (hd : ∀ i j, D i j = D j i)
    (u v w : ι → ℝ) (a : ℝ) (hw : w = a • u + (1-a) • v) :
    pair D w w - a * pair D u u - (1-a) * pair D v v =
      2*a*(1-a)*corrected D u v := by
  rw [hw, pair_linear, symmetric hd u (a • u + (1-a) • v),
    symmetric hd v (a • u + (1-a) • v), pair_linear, pair_linear, symmetric hd v u]
  unfold corrected
  ring

theorem three_zero {D : ι → ι → ℝ} (hd : ∀ i j, D i j = D j i)
    {u v w : ι → ℝ} {a : ℝ} (ha : a ≠ 0) (hb : a ≠ 1)
    (hw : w = a • u + (1-a) • v)
    (hu : pair D u u = 0) (hv : pair D v v = 0) (hz : pair D w w = 0) :
    corrected D u v = 0 := by
  have h := mixture hd u v w a hw
  rw [hu, hv, hz, mul_zero, mul_zero, sub_zero, sub_zero] at h
  exact (mul_eq_zero.mp h.symm).resolve_left
    (mul_ne_zero (mul_ne_zero two_ne_zero ha) (sub_ne_zero.mpr (Ne.symm hb)))

assert_no_sorry pair_linear
assert_no_sorry mixture
assert_no_sorry three_zero
assert_no_sorry two_sided
assert_no_sorry symmetric
assert_no_sorry polarization
assert_no_sorry zero_sum
assert_no_sorry range_eq
assert_no_sorry chart
#print axioms range_eq

end ReciprocalSeam.PairFlat
