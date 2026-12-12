import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset

/-! Transfer is counted from the double towards the vacant side. Work is
in units of 1/18. A common multiplicative change of meter is allowed in
the five-setting proof. No calibrated spectrum is assumed. -/

namespace ReciprocalSeam.Work

/-- Change of the quadratic field meter for an outgoing transfer j.
X includes the opening field and the mixed electric-magnetic term. -/
def cost (X j : ℝ) : ℝ := j ^ 2 - X * j

theorem swap_null (X d : ℝ) (hd : d ≠ 0) :
    cost X d = 0 ↔ X = d := by
  have h : cost X d = (d-X)*d := by unfold cost; ring
  rw [h, mul_eq_zero, sub_eq_zero, eq_comm (a := d) (b := X)]
  exact or_iff_left hd

theorem at_centre (u v : ℝ) :
    cost (u+v) u = -(u*v) ∧ cost (u+v) v = -(u*v) := by
  unfold cost
  constructor <;> ring

theorem single_outcome (d X u v : ℝ) (hd : d ≠ 0) (sum : u + v = d)
    (zero : cost X d = 0) :
    cost X u = 0 ↔ (u = 0 ∧ v = d) ∨ (v = 0 ∧ u = d) := by
  rw [(swap_null X d hd).mp zero, ← sum, (at_centre u v).1, neg_eq_zero, mul_eq_zero]
  constructor
  · rintro (h|h)
    · exact Or.inl ⟨h, by simp [h]⟩
    · exact Or.inr ⟨h, by simp [h]⟩
  · rintro (⟨h,_⟩|⟨h,_⟩)
    · exact Or.inl h
    · exact Or.inr h

/-- A context-independent price can close either centred branch equally. -/
theorem offset_alias (u v : ℝ) :
    ∃ k, cost (u+v) u + k = 0 ∧ cost (u+v) v + k = 0 := by
  exact ⟨u*v, by rw [(at_centre u v).1]; ring, by rw [(at_centre u v).2]; ring⟩

/-- In the family conserving the parent, the field alone favours halves. -/
theorem mean_excess (X u v : ℝ) :
    (cost X u + cost X v)/2 - cost X ((u+v)/2) = (u-v)^2/4 := by
  unfold cost
  ring

/-- Cost relative to the two controls, with independent constant offsets. -/
def test (a b j d g t : ℝ) : ℝ :=
  (a + g * j * t)^2 * (b + g * (j-d) * t)^2

def fourth (f : ℝ → ℝ) : ℝ := f 4 - 4*f 3 + 6*f 2 - 4*f 1 + f 0

set_option maxHeartbeats 1200000 in
theorem finite_difference (a b j d g : ℝ) :
    fourth (test a b j d g) = 24 * g^4 * (j * (j-d))^2 := by
  unfold fourth test
  ring

/- A finite ensemble of possible transfers. Use only its support. No
identification of individual outcomes between the five lists is required. -/
variable {ι : Type} (s : Finset ι) (p a b j : ι → ℝ) (d g : ℝ)

def score (t : ℝ) : ℝ :=
  ∑ i ∈ s, p i * test (a i) (b i) (j i) d g t

/-- Three settings suffice if every order gives one and the same
complementary pair of transfers, with arbitrary fixed offsets. -/
def quadratic (t : ℝ) : ℝ :=
  ∑ i ∈ s, p i * ((a i + g * j i * t) * (b i + g * (j i - d) * t))

theorem three (u v : ℝ) (pair : u + v = d)
    (weights : ∑ i ∈ s, p i = 1)
    (orders : ∀ i ∈ s, j i = u ∨ j i = v) :
    quadratic s p a b j d g 2 - 2 * quadratic s p a b j d g 1 +
      quadratic s p a b j d g 0 = -2 * g^2 * u * v := by
  unfold quadratic
  simp only [Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
  calc
    _ = ∑ i ∈ s, p i * (-2 * g^2 * u * v) := by
      refine Finset.sum_congr rfl fun i hi => ?_
      rcases orders i hi with h|h <;> rw [h, ← pair] <;> ring
    _ = _ := by rw [← Finset.sum_mul, weights, one_mul]

theorem measured :
    fourth (score s p a b j d g) =
      ∑ i ∈ s, p i * (24 * g^4 * (j i * (j i-d))^2) := by
  unfold fourth score
  simp only [Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [← finite_difference]
  unfold fourth
  ring

theorem no_hidden_split (p_pos : ∀ i ∈ s, 0 < p i) (gain : g ≠ 0) :
    fourth (score s p a b j d g) = 0 ↔
      ∀ i ∈ s, j i = 0 ∨ j i = d := by
  rw [measured, Finset.sum_eq_zero_iff_of_nonneg (by
    intro i hi
    have := p_pos i hi
    positivity)]
  apply forall_congr'
  intro i
  apply forall_congr'
  intro hi
  have hp := (p_pos i hi).ne'
  simp [mul_eq_zero, hp, gain, sub_eq_zero]

/-- One branch with a half transfer contributes a fixed positive amount
to the score. Any other branch contributes a nonnegative amount. -/
theorem half_bound (hp : ∀ i ∈ s, 0 ≤ p i) {k : ι} (hk : k ∈ s)
    (half : j k = d / 2) :
    p k * (3/2 * (g*d)^4) ≤ fourth (score s p a b j d g) := by
  rw [measured]
  have lower := Finset.single_le_sum
    (f := fun i => p i * (24 * g^4 * (j i * (j i-d))^2)) (fun i hi => by
      have := hp i hi
      positivity) hk
  dsimp only at lower
  rw [half] at lower
  convert lower using 1
  ring

end ReciprocalSeam.Work

#print axioms ReciprocalSeam.Work.single_outcome
#print axioms ReciprocalSeam.Work.no_hidden_split
#print axioms ReciprocalSeam.Work.half_bound
