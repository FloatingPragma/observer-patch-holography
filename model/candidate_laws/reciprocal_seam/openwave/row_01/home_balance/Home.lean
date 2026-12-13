import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Two single loads at the leaves of a closed path through a vacancy.
A sum of zero means absolute calibration with no other source.
Booking changes alone do not imply this hypothesis. -/
namespace ReciprocalSeam.Home

def Whole (u v d : ℝ) : Prop := (u = 0 ∧ v = d) ∨ (v = 0 ∧ u = d)
def Weak (x u v : ℝ) : Prop := x = u ∨ x = v
def Single (x c u v : ℝ) : Prop := x = c ∨ Weak x u v

theorem closure {a b x y : ℝ} (left : a = x) (right : b = y)
    (vacant : -a - b = 0) : x + y = 0 := by linarith

theorem isolated {x c u v d : ℝ} (hc : c ≠ 0) (hp : u + v = d)
    (stock : Single x c u v) (cal : x = 0) : Whole u v d := by
  rcases stock with h | h | h
  · exact (hc (h.symm.trans cal)).elim
  · exact .inl ⟨by linarith, by linarith⟩
  · exact .inr ⟨by linarith, by linarith⟩

/-- Same family suffices, with no specified charge or weak order. -/
theorem match_family {x y c u v d : ℝ} (hc : c ≠ 0) (hd : d ≠ 0)
    (hp : u + v = d) (cal : x + y = 0)
    (same : (x = c ∧ y = c) ∨ (Weak x u v ∧ Weak y u v)) : Whole u v d := by
  rcases same with ⟨hx, hy⟩ | ⟨hx, hy⟩
  · exact (hc (by linarith)).elim
  · apply isolated hc hp (Or.inr hx)
    rcases hx with h | h <;> rcases hy with k | k
    · linarith
    · exact (hd (by linarith)).elim
    · exact (hd (by linarith)).elim
    · linarith

def Pair (c u v : ℝ) : Prop :=
  ∃ x y, Single x c u v ∧ Single y c u v ∧ x + y = 0

/-- Without tags a colour can exactly offset one weak stock. -/
theorem pair_iff {c u v d : ℝ} (hc : c ≠ 0) (hd : d ≠ 0) (hp : u + v = d) :
    Pair c u v ↔ Whole u v d ∨ u = -c ∨ v = -c := by
  constructor
  · rintro ⟨x, y, hx, hy, h⟩
    rcases hx with e | e <;> rcases hy with f | f
    · exact (hc (by linarith)).elim
    · right
      rcases f with f | f
      · left; linarith
      · right; linarith
    · right
      rcases e with e | e
      · left; linarith
      · right; linarith
    · exact .inl (match_family hc hd hp h (.inr ⟨e, f⟩))
  · rintro ((⟨hu, _⟩ | ⟨hv, _⟩) | hu | hv)
    · exact ⟨u, u, .inr (.inl rfl), .inr (.inl rfl), by linarith⟩
    · exact ⟨v, v, .inr (.inr rfl), .inr (.inr rfl), by linarith⟩
    · exact ⟨c, u, .inl rfl, .inr (.inl rfl), by linarith⟩
    · exact ⟨c, v, .inl rfl, .inr (.inr rfl), by linarith⟩

/-- At colour +1, if both weak charges are nonpositive the singles
must cover three per double. Whole shares always suffice there. -/
theorem capacity {s n a b : ℕ} {u v : ℝ}
    (hu : u ≤ 0) (hv : v ≤ 0) (cal : (s : ℝ) - a - b + a*u + b*v - 3*n = 0) :
    3*n ≤ s := by
  have h : 3*(n : ℝ) ≤ s := by
    nlinarith [mul_nonpos_of_nonneg_of_nonpos (Nat.cast_nonneg a) hu,
      mul_nonpos_of_nonneg_of_nonpos (Nat.cast_nonneg b) hv]
  exact_mod_cast h

theorem enough {s n : ℕ} (capacity : 3*n ≤ s) :
    ∃ a : ℕ, a ≤ s ∧ (s : ℝ) - a + a*(0:ℝ) - 3*n = 0 := by
  refine ⟨s - 3*n, Nat.sub_le _ _, ?_⟩
  rw [Nat.cast_sub capacity, Nat.cast_mul, Nat.cast_ofNat]
  ring

assert_no_sorry match_family
assert_no_sorry pair_iff
#print axioms capacity
#print axioms enough
end ReciprocalSeam.Home
