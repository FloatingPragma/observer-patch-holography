import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic

/- Counts one copy of each subset. The signed difference operator first
   inserts the new stock, then subtracts the branch omitting it. -/
namespace ReciprocalSeam.ChiralResponse

def addStock (q : ℝ) (f : ℝ → ℝ) (x : ℝ) : ℝ :=
  f (x + q) - f x

def oddMinusEven (a b c u v : ℝ) (n : ℕ) : ℝ :=
  addStock a (addStock b (addStock c (addStock u
    (addStock v (fun x => x ^ n))))) 0

-- Order five is the first signed moment sensitive to all five responses.
set_option maxHeartbeats 8000000 in
theorem signed_moments (a b c u v : ℝ) :
    oddMinusEven a b c u v 0 = 0 ∧
    oddMinusEven a b c u v 1 = 0 ∧
    oddMinusEven a b c u v 2 = 0 ∧
    oddMinusEven a b c u v 3 = 0 ∧
    oddMinusEven a b c u v 4 = 0 ∧
    oddMinusEven a b c u v 5 = 120 * a * b * c * u * v := by
  unfold oddMinusEven addStock
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩ <;> ring

theorem whole (a b c u v d : ℝ)
    (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0) (parent : u + v = d) :
    oddMinusEven a b c u v 5 = 0 ↔ (u = 0 ∧ v = d) ∨ (v = 0 ∧ u = d) := by
  rw [(signed_moments a b c u v).2.2.2.2.2]
  have hn : 120 * a * b * c ≠ 0 :=
    mul_ne_zero (mul_ne_zero (mul_ne_zero (by norm_num) ha) hb) hc
  simp only [mul_eq_zero, hn, false_or]
  constructor
  · rintro (h | h)
    · exact Or.inl ⟨h, by simpa [h] using parent⟩
    · exact Or.inr ⟨h, by simpa [h] using parent⟩
  · rintro (⟨h,_⟩ | ⟨h,_⟩)
    · exact Or.inl h
    · exact Or.inr h

end ReciprocalSeam.ChiralResponse
