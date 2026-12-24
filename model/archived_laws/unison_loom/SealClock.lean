import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Conditional implications for the Loom final sign.
The detector, numerical evaluations, assignment of contact times and
optical response of a flight are separate hypotheses in SEAL.md. -/
namespace Loom.SealClock

/-- One term of the likelihood envelope. P includes the Taylor remainder.
The linear term is summed before maximizing over a common parameter. -/
theorem tangent {q P s : ℝ} (hq : 0 < q) (hP : 0 < P) (h : q ≤ P+s) :
    Real.log q ≤ Real.log P + s/P := by
  have t := Real.log_le_sub_one_of_pos (div_pos hq hP)
  rw [Real.log_div hq.ne' hP.ne'] at t
  have b : q/P-1 ≤ s/P := by
    field_simp
    linarith
  linarith

/-- A closed trip starting and ending within one local period. -/
theorem five {a b c d e f : ℝ} (ha : f ≤ a) (hb : f ≤ b) (hc : f ≤ c)
    (hd : f ≤ d) (he : f ≤ e) (time : a+b+c+d+e ≤ 1) : f ≤ 1/5 := by
  linarith

/-- Percentages use the rounded lower bound in active periods. -/
theorem waiting {f u w : ℝ} (hf : f ≤ 1/5) (hu : 408/1000 ≤ u)
    (sum : f+w=u) : 26*u ≤ 51*w := by
  linarith

/-- Cancel four independent clock offsets on the opposite hands. -/
theorem cycle {a b c d x y z w : ℝ}
    (p : 1 ≤ x) (q : 1 ≤ y) (r : 1 ≤ z) (s : 1 ≤ w)
    (ha : x ≤ 1+a-b) (hb : y ≤ 1+b-c) (hc : z ≤ 1+c-d)
    (hd : w ≤ 1+d-a) :
    x=1 ∧ y=1 ∧ z=1 ∧ w=1 ∧ a=b ∧ b=c ∧ c=d := by
  refine ⟨?_,?_,?_,?_,?_,?_,?_⟩ <;> linarith

/-- Six transmissions cost at least six times the reference length.
An earlier interval of width B contains at least a sixth of the later
optical budget. The receiving interval has no extra processing. -/
theorem early {A : ℝ → ℝ} (order : StrictMono A) {u v B L late : ℝ}
    (budget : 6*L ≤ late) (growth : late ≤ 6*(A (u+B)-A u))
    (prompt : A v-A u ≤ L) : v ≤ u+B := by
  apply order.le_iff_le.mp
  linarith

/-- All 23 earlier flights complete before write 156.
The transfer hypothesis applies to each launch up to age 154.
B may be enlarged to one quarter for the sensitivity test. -/
theorem flights (t : ℕ → ℝ) {B : ℝ} (upper : B ≤ 1/4)
    (start : t 0 ≤ 87)
    (next : ∀ j : ℕ, j < 23 → t j ≤ 154 → t (j+1) ≤ t j+B) :
    ∀ n : ℕ, n ≤ 23 → t n ≤ 87+n*B ∧ t n ≤ 154 := by
  intro n
  induction n with
  | zero =>
    intro _
    simp only [Nat.cast_zero, zero_mul, add_zero]
    exact ⟨start, by linarith⟩
  | succ j ih =>
    intro h
    obtain ⟨earlier,small⟩ := ih (Nat.le_of_succ_le h)
    have hx := next j h small
    have a : ((j+1 : ℕ) : ℝ) ≤ 23 := by exact_mod_cast h
    have b : t (j+1) ≤ 87+((j+1 : ℕ) : ℝ)*B := by
      rw [Nat.cast_add, Nat.cast_one, add_mul, one_mul]
      linarith
    have p : 0 ≤ ((j+1 : ℕ) : ℝ) := Nat.cast_nonneg _
    have cap := mul_le_mul_of_nonneg_left upper p
    exact ⟨b,by linarith⟩

assert_no_sorry tangent
assert_no_sorry five
assert_no_sorry waiting
assert_no_sorry cycle
assert_no_sorry early
assert_no_sorry flights
end Loom.SealClock
