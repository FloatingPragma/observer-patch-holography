import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Cancelling ordinary exclusive clock marks on a Duet journey

Condition on a stratum with n pooled ordinary exclusive ready marks and
f additional home ticks. The assumption is that, even given this stratum,
the n ordinary labels are independent, each with home weight p/(p+q)
and relay weight q/(p+q). The recursion below encodes exactly that
assumption. It permits dependence between n and f, but selecting f from
the ordinary labels can invalidate the conditional law.

The detector uses the two recorded counts. It need not know the labels
of the extra ticks. The results are about expectations. Whether a physical
delay would insert such ticks, and how the conditioning is achieved,
are separate questions.
-/

namespace OPH.Duet.Delay

noncomputable section

/-- Expected score after n ordinary marks, starting with h home and
r relay ticks. Recursion on a label is a way to sum its probabilities.
The score uses no order between the two local clocks. -/
def expected (p q : ℝ) (score : ℕ → ℕ → ℝ) : ℕ → ℕ → ℕ → ℝ
  | 0, h, r => score h r
  | n + 1, h, r =>
      p / (p + q) * expected p q score n (h + 1) r +
      q / (p + q) * expected p q score n h (r + 1)

def relayWeight (p q u : ℝ) : ℝ := 1 + (1 - u) * p / q

/-- One ordinary mark contributes mean factor one at this pair of arguments. -/
theorem one_label {p q : ℝ} (hp : 0 < p) (hq : 0 < q) (u : ℝ) :
    p / (p + q) * u + q / (p + q) * relayWeight p q u = 1 := by
  have hd := (add_pos hp hq).ne'
  unfold relayWeight
  field_simp
  ring

/-- The full bivariate probability generating function at any finite
number of ordinary marks, including both initial offsets. -/
theorem joint_pgf (p q u v : ℝ) (n h r : ℕ) :
    expected p q (fun x y => u^x * v^y) n h r =
      u^h * v^r * (p / (p + q) * u + q / (p + q) * v)^n := by
  induction n generalizing h r with
  | zero => simp [expected]
  | succ n ih =>
    rw [expected, ih, ih, pow_succ u, pow_succ v, pow_succ _ n]
    ring

/-- With f extra home ticks the ordinary marks cancel for every n. -/
theorem cancel {p q : ℝ} (hp : 0 < p) (hq : 0 < q) (u : ℝ) (n f : ℕ) :
    expected p q (fun x y => u^x * (relayWeight p q u)^y) n f 0 = u^f := by
  rw [joint_pgf, one_label hp hq]
  simp

/-- The second moment still depends on n. Conditioning away the mean
does not give a uniform variance bound over unbounded journeys. -/
theorem second_moment {p q : ℝ} (hp : 0 < p) (hq : 0 < q) (u : ℝ) (n f : ℕ) :
    expected p q (fun x y => (u^x * (relayWeight p q u)^y)^2) n f 0 =
      (u^2)^f * (1 + (1 - u)^2 * p / q)^n := by
  have hd := (add_pos hp hq).ne'
  have label : p / (p + q) * u^2 + q / (p + q) * (relayWeight p q u)^2 =
      1 + (1 - u)^2 * p / q := by
    unfold relayWeight
    field_simp
    ring
  have score : (fun x y : ℕ => (u^x * (relayWeight p q u)^y)^2) =
      (fun x y => (u^2)^x * ((relayWeight p q u)^2)^y) := by
    funext x y
    rw [mul_pow, ← pow_mul, ← pow_mul, ← pow_mul, ← pow_mul,
      Nat.mul_comm x 2, Nat.mul_comm y 2]
  rw [score, joint_pgf, label, pow_zero, mul_one]

/-- Linear comparison in home ticks, with relay ticks multiplied by p/q. -/
theorem difference {p q : ℝ} (hp : 0 < p) (hq : 0 < q) (n h r : ℕ) :
    expected p q (fun x y => (x : ℝ) - p / q * y) n h r =
      (h : ℝ) - p / q * r := by
  induction n generalizing h r with
  | zero => rfl
  | succ n ih =>
    have hd := (add_pos hp hq).ne'
    rw [expected, ih, ih, Nat.cast_add_one, Nat.cast_add_one]
    field_simp
    ring

variable {ι : Type*} (S : Finset ι) (mass : ι → ℝ) (n f : ι → ℕ)

/-- Arbitrary finite mixing of ordinary and extra counts. -/
def mixture (p q u : ℝ) : ℝ :=
  ∑ i ∈ S, mass i *
    expected p q (fun x y => u^x * (relayWeight p q u)^y) (n i) (f i) 0

theorem mixture_pgf {p q : ℝ} (hp : 0 < p) (hq : 0 < q) (u : ℝ) :
    mixture S mass n f p q u = ∑ i ∈ S, mass i * u^(f i) := by
  unfold mixture
  simp_rw [cancel hp hq]

/-- A single exact transform at an interior argument suffices. A stratum
of positive mass with even one extra tick forces a strict deficit. -/
theorem detects {p q u : ℝ} (hp : 0 < p) (hq : 0 < q)
    (hu : 0 < u) (hu' : u < 1)
    (nonneg : ∀ i ∈ S, 0 ≤ mass i) (total : ∑ i ∈ S, mass i = 1) :
    mixture S mass n f p q u = 1 ↔ ∀ i ∈ S, 0 < mass i → f i = 0 := by
  rw [mixture_pgf S mass n f hp hq]
  constructor
  · intro eq i hi hpos
    by_contra hf
    have lt : (∑ j ∈ S, mass j * u^(f j)) < ∑ j ∈ S, mass j := by
      apply Finset.sum_lt_sum
      · intro j hj
        exact mul_le_of_le_one_right (nonneg j hj) (pow_le_one₀ hu.le hu'.le)
      · exact ⟨i, hi, mul_lt_of_lt_one_right hpos (pow_lt_one₀ hu.le hu' hf)⟩
    exact lt.ne (eq.trans total.symm)
  · intro noExtra
    refine Eq.trans (Finset.sum_congr rfl ?_) total
    intro i hi
    rcases (nonneg i hi).eq_or_lt with zero | pos
    · rw [← zero, zero_mul]
    · rw [noExtra i hi pos, pow_zero, mul_one]

assert_no_sorry one_label
assert_no_sorry joint_pgf
assert_no_sorry cancel
assert_no_sorry second_moment
assert_no_sorry difference
assert_no_sorry mixture_pgf
assert_no_sorry detects

end
end OPH.Duet.Delay
