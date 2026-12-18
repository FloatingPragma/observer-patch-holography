import Mathlib.Analysis.SpecialFunctions.Complex.Circle
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Finite conditional whole-sphere test from the gauge paper, section
"What is proved, and what remains". The four subgroup orders are the
menu in Screen/SMStructureAdequacySurface.lean. On the order-k quotient
the primitive character is z^k and the colour determinant is z^6.

Faces index oriented consecutive increments of a sweep. Applying this
arithmetic requires a common-source closed sweep, its character law and
control of the lift, not just small observed determinant increments.
No inference of a physical bundle or flux calibration is made here.
-/

namespace Loom.Sweep

open Real

def Menu (k : ℤ) : Prop := k = 1 ∨ k = 2 ∨ k = 3 ∨ k = 6

theorem character (k : ℤ) (hk : Menu k) (z : Circle) :
    (z ^ k) ^ (6 / k : ℤ) = z ^ (6 : ℤ) := by
  rw [← zpow_mul]
  have h : k * (6 / k) = 6 := by
    rcases hk with rfl | rfl | rfl | rfl <;> decide
  rw [h]

variable {F : Type*} [Fintype F]

def Winding (θ : F → ℝ) (w : ℤ) : Prop :=
  ∑ a, θ a = (w : ℝ) * (2 * π)

def Compatible (n : ℤ) (θ φ : F → ℝ) : Prop :=
  ∀ a, Circle.exp (θ a) = (Circle.exp (φ a)) ^ n

/-- A closed product implies an integer sweep winding. -/
theorem winding_of_closed (φ : F → ℝ) (h : ∏ a, Circle.exp (φ a) = 1) :
    ∃ m, Winding φ m := by
  classical
  have law (s : Finset F) : Circle.exp (∑ a ∈ s, φ a) = ∏ a ∈ s, Circle.exp (φ a) := by
    induction s using Finset.induction_on with
    | empty => simp
    | @insert a s ha ih => rw [Finset.sum_insert ha, Finset.prod_insert ha, Circle.exp_add, ih]
  exact Circle.exp_eq_one.mp ((law Finset.univ).trans h)

theorem reversal {θ : F → ℝ} {w : ℤ} (h : Winding θ w) :
    Winding (fun a => -θ a) (-w) := by
  unfold Winding at *
  rw [Finset.sum_neg_distrib, h, Int.cast_neg, neg_mul]

variable {θ φ : F → ℝ} {n m w k : ℤ}

/-- The unknown branch integers enter the winding with a minus sign. -/
theorem branches (hc : Compatible n θ φ) (hw : Winding θ w) (hm : Winding φ m) :
    ∃ b : F → ℤ, (∀ a, θ a = n * φ a - (b a : ℝ) * (2 * π)) ∧
      w = n*m - ∑ a, b a := by
  have lift (a : F) : ∃ t : ℤ, n * φ a = θ a + (t : ℝ) * (2*π) := by
    apply Circle.exp_eq_exp.mp
    rw [Circle.exp_intCast_mul, hc a]
  choose b hb using lift
  have eq (a : F) : θ a = n * φ a - (b a : ℝ) * (2*π) := by linarith [hb a]
  refine ⟨b, eq, ?_⟩
  have cast : (w : ℝ) * (2*π) = ((n : ℝ)*m - ∑ a, (b a : ℝ)) * (2*π) := by
    calc
      _ = ∑ a, θ a := hw.symm
      _ = ∑ a, ((n : ℝ)*φ a - (b a : ℝ)*(2*π)) := Finset.sum_congr rfl fun a _ => eq a
      _ = _ := by
        rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.sum_mul, hm]
        ring
  have h := mul_right_cancel₀ (show 2*π ≠ 0 by linarith [Real.pi_pos]) cast
  exact_mod_cast h

omit [Fintype F] in
/-- One sufficient primitive-turn bound works for all four hypotheses. -/
theorem uniform_bound (hk : Menu k) (hp : ∀ a, |φ a| < π / 6) :
    ∀ a, |((6/k : ℤ) : ℝ) * φ a| < π := by
  have h : |((6/k : ℤ) : ℝ)| ≤ 6 := by
    rcases hk with rfl | rfl | rfl | rfl <;> norm_num
  intro a
  rw [abs_mul]
  exact lt_of_le_of_lt (mul_le_mul_of_nonneg_right h (abs_nonneg _)) (by linarith [hp a])

omit [Fintype F] in
/-- Bound the turn in the powered primitive lift as well as the observed turn. -/
theorem small_lift (hc : Compatible n θ φ)
    (ht : ∀ a, |θ a| < π) (hp : ∀ a, |(n : ℝ) * φ a| < π) :
    ∀ a, θ a = (n : ℝ) * φ a := by
  intro a
  have hx := abs_lt.mp (ht a)
  have hy := abs_lt.mp (hp a)
  have he : Circle.exp (θ a) = Circle.exp ((n : ℝ)*φ a) := by
    rw [Circle.exp_intCast_mul, hc a]
  rw [← Circle.arg_exp hx.1 hx.2.le, he, Circle.arg_exp hy.1 hy.2.le]

theorem small_winding (hc : Compatible n θ φ) (hw : Winding θ w) (hm : Winding φ m)
    (ht : ∀ a, |θ a| < π) (hp : ∀ a, |(n : ℝ) * φ a| < π) :
    w = n*m := by
  have cast : (w : ℝ) * (2*π) = ((n : ℝ)*m) * (2*π) := by
    calc
      _ = ∑ a, θ a := hw.symm
      _ = ∑ a, (n : ℝ) * φ a := Finset.sum_congr rfl fun a _ => small_lift hc ht hp a
      _ = _ := by rw [← Finset.mul_sum, hm, mul_assoc]
  exact_mod_cast mul_right_cancel₀ (show 2*π ≠ 0 by linarith [Real.pi_pos]) cast

theorem unit_selects_six (hk : Menu k) (hc : Compatible (6/k) θ φ)
    (hw : Winding θ w) (unit : w = 1 ∨ w = -1)
    (closed : ∏ a, Circle.exp (φ a) = 1) (ht : ∀ a, |θ a| < π)
    (hp : ∀ a, |((6/k : ℤ) : ℝ) * φ a| < π) : k = 6 := by
  obtain ⟨m, hm⟩ := winding_of_closed φ closed
  have div := small_winding hc hw hm ht hp
  rcases hk with rfl | rfl | rfl | rfl <;> norm_num at div ⊢ <;> omega

/-- Several certified windings can also exclude all proper quotients
of the diagonal kernel when an integer combination gives one. -/
theorem combined (hk : Menu k) {w₁ w₂ m₁ m₂ a b : ℤ}
    (h₁ : w₁ = (6/k)*m₁) (h₂ : w₂ = (6/k)*m₂)
    (bezout : a*w₁ + b*w₂ = 1) : k = 6 := by
  have h : (6/k)*(a*m₁ + b*m₂) = 1 := by
    rw [h₁, h₂] at bezout
    linear_combination bezout
  generalize a*m₁ + b*m₂ = m' at h
  rcases hk with rfl | rfl | rfl | rfl <;> norm_num at h ⊢ <;> omega

/-- Even a unit sweep with arbitrarily small principal observed turns can
match *each* higher power. Choose the other lift on one positive face.
All primitive turns are principal and sum to zero, but one powered turn
crosses the cut. This is an ambiguity of the sampled character data. -/
theorem aliases (hn : 2 ≤ n) (hw : Winding θ 1) (ht : ∀ a, |θ a| < π) :
    ∃ ψ : F → ℝ, Compatible n θ ψ ∧ Winding ψ 0 ∧ (∀ a, |ψ a| < π) ∧
      ∃ a, π < |(n : ℝ) * ψ a| := by
  classical
  unfold Winding at hw
  have pos : ∃ a, 0 < θ a := by
    by_contra h
    have hsum : ∑ a, θ a ≤ 0 :=
      Finset.sum_nonpos fun a _ => le_of_not_gt fun p => h ⟨a, p⟩
    rw [hw, Int.cast_one] at hsum
    linarith [Real.pi_pos]
  obtain ⟨a₀, ha⟩ := pos
  let ψ (a : F) := (θ a - if a = a₀ then 2*π else 0) / (n : ℝ)
  have hn' : (2 : ℝ) ≤ n := by exact_mod_cast hn
  have hp : 0 < (n : ℝ) := by linarith
  have eq (a : F) : (n : ℝ) * ψ a = θ a - (if a = a₀ then 2*π else 0) :=
    mul_div_cancel₀ _ hp.ne'
  refine ⟨ψ, ?_, ?_, ?_, a₀, ?_⟩
  · intro a
    rw [← Circle.exp_intCast_mul, eq]
    by_cases h : a = a₀
    · rw [if_pos h, Circle.exp_sub_two_pi]
    · rw [if_neg h, sub_zero]
  · unfold Winding
    apply mul_left_cancel₀ hp.ne'
    rw [Finset.mul_sum]
    simp [eq, Finset.sum_sub_distrib, hw]
  · intro a
    have hpi := mul_le_mul_of_nonneg_left hn' Real.pi_pos.le
    unfold ψ
    rw [abs_div, abs_of_pos hp, div_lt_iff₀ hp, abs_lt]
    by_cases h : a = a₀
    · rw [if_pos h, h]
      constructor <;> linarith [(abs_lt.mp (ht a₀)).2, Real.pi_pos]
    · rw [if_neg h]
      constructor <;> linarith [(abs_lt.mp (ht a)).1, (abs_lt.mp (ht a)).2, Real.pi_pos]
  · rw [eq, if_pos rfl]
    have h := (abs_lt.mp (ht a₀)).2
    exact lt_of_lt_of_le (show π < -(θ a₀ - 2*π) by linarith) (neg_le_abs _)

assert_no_sorry character
assert_no_sorry winding_of_closed
assert_no_sorry reversal
assert_no_sorry branches
assert_no_sorry uniform_bound
assert_no_sorry small_lift
assert_no_sorry small_winding
assert_no_sorry unit_selects_six
assert_no_sorry combined
assert_no_sorry aliases

end Loom.Sweep
