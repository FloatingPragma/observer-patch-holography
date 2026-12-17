import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.RailRadial

/-- Coefficients of the inverse of a series whose constant coefficient is one. -/
noncomputable def recip (r : ℕ → ℝ) : ℕ → ℝ
  | 0 => 1
  | n + 1 => -∑ i : Fin (n + 1), r (n + 1 - i.val) * recip r i.val
termination_by n => n
decreasing_by exact i.isLt

theorem recipPrefix {r s : ℕ → ℝ} (n : ℕ)
    (same : ∀ i ≤ n, r i = s i) : recip r n = recip s n := by
  induction n using Nat.strong_induction_on with
  | h n ih =>
    cases n with
    | zero => simp [recip]
    | succ n =>
      rw [recip, recip]
      congr 1
      refine Finset.sum_congr rfl ?_
      intro i hi
      have lt := i.isLt
      rw [same _ (Nat.sub_le _ _), ih i.val lt (fun j hj => same j (by omega))]

/-- Entries begin at the measured end. A link stores the square of the
positive symmetric coupling, unchanged by rescaling hidden coordinates. -/
inductive Chain
  | tip (d : ℝ)
  | step (d k : ℝ) (inner : Chain)

def depth : Chain → ℕ
  | .tip _ => 1
  | .step _ _ p => depth p + 1

theorem deep (p : Chain) : 0 < depth p := by cases p <;> simp [depth]

/-- The measured return obeys the Schur relation at each visible link.
Only the normalization and first coefficient of the last layer are used. -/
def reads (m : ℝ) : Chain → (ℕ → ℝ) → Prop
  | .tip d, r => r 0 = 1 ∧ r 1 = d
  | .step d k p, r => r 0 = 1 ∧ r 1 = d ∧ 0 < k ∧
      ∃ a, reads m p a ∧ ∀ i, recip r (i+2) = (if i = 0 then m else 0) - k * a i

theorem norm {m : ℝ} {p : Chain} {r : ℕ → ℝ} (h : reads m p r) : r 0 = 1 := by
  cases p <;> exact h.1

/-- Two histories of the same finite depth, equal through 2n-1,
recover identical diagonals and squared links at every layer. -/
theorem recover {m : ℝ} {p q : Chain} {r s : ℕ → ℝ}
    (left : reads m p r) (right : reads m q s)
    (size : depth p = depth q) (same : ∀ i < 2 * depth p, r i = s i) : p = q := by
  induction p generalizing q r s with
  | tip d =>
    cases q with
    | tip e =>
      have he : d = e := left.2.symm.trans ((same 1 (by simp [depth])).trans right.2)
      rw [he]
    | step e k q =>
      have h := deep q
      simp only [depth] at size
      omega
  | step d k p ih =>
    have h := deep p
    cases q with
    | tip e =>
      simp only [depth] at size
      omega
    | step e l q =>
      simp only [depth] at same size
      rcases left with ⟨_, hd, hk, a, ha, ra⟩
      rcases right with ⟨_, he, _, b, hb, rb⟩
      have de : d = e := hd.symm.trans ((same 1 (by omega)).trans he)
      have inner (i : ℕ) (hi : i < 2 * depth p) : k * a i = l * b i := by
        have eq := recipPrefix (r := r) (s := s) (i+2) (fun j hj => same j (by omega))
        rw [ra, rb] at eq
        linarith
      have kl := inner 0 (by omega)
      rw [norm ha, norm hb, mul_one, mul_one] at kl
      subst l
      have pq := ih ha hb (by omega)
        (fun i hi => mul_left_cancel₀ (ne_of_gt hk) (inner i hi))
      rw [de, pq]

/-- Three calibrated diagonal readings recover the two geometric contrasts
and predict the independent quadrupole. -/
theorem readings (a b g d u v w t : ℝ)
    (mono : u = 2 - g*a)
    (dip : v = 2 - g*(a+2*b))
    (quad : w = 2 - g*(a+6*b))
    (shift : t = 2 - g*a - d) :
    u-v = 2*g*b ∧ u-t = d ∧ w = 3*v-2*u := by
  rw [mono, dip, quad, shift]
  constructor
  · ring
  constructor <;> ring

theorem positiveRate (a b s : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hs : 0 < s) (eq : s*a^2 = s*b^2) : a = b := by
  have h := mul_left_cancel₀ (ne_of_gt hs) eq
  have z : (a-b)*(a+b) = 0 := by nlinarith
  exact sub_eq_zero.mp ((mul_eq_zero.mp z).resolve_right (ne_of_gt (add_pos ha hb)))

assert_no_sorry recover
assert_no_sorry readings
assert_no_sorry positiveRate

end ReciprocalSeamV4.RailRadial
