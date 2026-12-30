import Mathlib.Data.Real.Basic
import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Consequences of the three-payee balance for sharp additive stock readings. -/
namespace OPH.ForkBalance

theorem adjacent_change (w n p z : ℝ) (turn : 3*n = w+p+z) :
    |z-n| ≤ 2 * max |n-w| |n-p| := by
  have h : z-n = (n-w)+(n-p) := by linarith
  calc |z-n| = |(n-w)+(n-p)| := by rw [h]
       _ ≤ |n-w|+|n-p| := abs_add_le ..
       _ ≤ 2 * max |n-w| |n-p| := by
         linarith [le_max_left |n-w| |n-p|, le_max_right |n-w| |n-p|]

def Whole (r : ℝ) : Prop := ∃ k : ℤ, r = k

private lemma third_neighbour {x a b c : ℝ} (balance : 3*x = a+b+c)
    (hx : Whole x) (hb : Whole b) (hc : Whole c) : Whole a := by
  obtain ⟨i, rfl⟩ := hx
  obtain ⟨j, rfl⟩ := hb
  obtain ⟨k, rfl⟩ := hc
  exact ⟨3*i-j-k, by push_cast; linarith⟩

/-- Six measured stock responses suffice even with arbitrary real exterior
    gains. No numerical equality of the four reference responses is needed. -/
theorem all_stocks {c n t m z p w y : ℝ}
    (center : 3*c = m+z+t) (north : 3*n = w+p+z)
    (hc : Whole c) (hn : Whole n) (ht : Whole t) (hz : Whole z) :
    (Whole p ∧ Whole y) ↔ (Whole c ∧ Whole n ∧ Whole t ∧ Whole m ∧
                             Whole z ∧ Whole p ∧ Whole w ∧ Whole y) := by
  constructor
  · rintro ⟨hp, hy⟩
    exact ⟨hc, hn, ht, third_neighbour center hc hz ht, hz, hp,
           third_neighbour north hn hp hz, hy⟩
  · rintro ⟨_, _, _, _, _, hp, _, hy⟩
    exact ⟨hp, hy⟩

/-- The N/Z reference is opposed under a common command. The measured turn
    balance then predicts an opposite product of W/P phases to two N phases. -/
theorem opposed_product {w n p z : ℂ} (nonzero : n ≠ 0)
    (turn : n^3 = w*p*z) (opposed : z = -n) : w*p = -(n^2) := by
  have h : n*(w*p+n^2) = 0 := by
    calc n*(w*p+n^2) = n^3-w*p*(-n) := by ring
         _ = 0 := by rw [← opposed, ← turn, sub_self]
  exact eq_neg_of_add_eq_zero_left ((mul_eq_zero.mp h).resolve_left nonzero)

end OPH.ForkBalance
