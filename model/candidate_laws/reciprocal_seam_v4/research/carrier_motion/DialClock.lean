import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.DialClock

/-- Two sampled windows sharing a terminal probability cannot be rejected. -/
theorem overlap (a b p e : ℝ) (ha : |a-p| ≤ e) (hb : |b-p| ≤ e) :
    |a-b| ≤ 2*e := by
  obtain ⟨a₀,a₁⟩ := abs_le.mp ha
  obtain ⟨b₀,b₁⟩ := abs_le.mp hb
  exact abs_le.mpr ⟨by linarith, by linarith⟩

/-- Every compatible path of anonymous tags gives the same offsets.
Only true consecutive edges have to be present. -/
theorem unique_offsets {Tag : Type*} (edge : Tag → Tag → ℤ → Prop)
    (v : Tag → ℤ) (consistent : ∀ a b g, edge a b g → v b - v a = g)
    (tag : ℕ → Tag) (date : ℕ → ℤ) (last : ℕ)
    (accepted : ∀ i, i < last →
      edge (tag i) (tag (i+1)) (date (i+1) - date i)) :
    ∀ j, j ≤ last → v (tag j) - v (tag 0) = date j - date 0 := by
  intro j
  induction j with
  | zero => intro _; simp
  | succ j ih =>
      intro h
      have e := consistent _ _ _ (accepted j h)
      have prev := ih (Nat.le_of_succ_le h)
      linarith

/-- For a minimum-variance lift, moving either extreme by one turn
cannot improve squared distance even before recentering. -/
theorem one_turn (a b m t : ℝ) (ht : 0 < t)
    (ha : (a-m)^2 ≤ (a+t-m)^2)
    (hb : (b-m)^2 ≤ (b-t-m)^2) : b-a ≤ t := by
  apply le_of_mul_le_mul_left _ ht
  linarith

/-- The pair-gap identity for the seven equally weighted modes. -/
theorem seven (a b c d e f g : ℝ) :
    (a-b)^2+(a-c)^2+(a-d)^2+(a-e)^2+(a-f)^2+(a-g)^2+
    (b-c)^2+(b-d)^2+(b-e)^2+(b-f)^2+(b-g)^2+
    (c-d)^2+(c-e)^2+(c-f)^2+(c-g)^2+
    (d-e)^2+(d-f)^2+(d-g)^2+(e-f)^2+(e-g)^2+(f-g)^2 =
    7*(a^2+b^2+c^2+d^2+e^2+f^2+g^2)-(a+b+c+d+e+f+g)^2 := by
  ring

/-- Comparing two modular references cancels the choice of common path length. -/
theorem reference_ratio (l v w : ℝ) (hl : l ≠ 0) (hv : v ≠ 0) (hw : w ≠ 0) :
    (l/v)/(l/w) = w/v := by field_simp

/-- The ratio of two elapsed intervals at one home is reference independent. -/
theorem interval_ratio (s t a b c d : ℝ) (ht : t ≠ 0) (h : d-c ≠ 0) :
    ((s+b*t)-(s+a*t))/((s+d*t)-(s+c*t)) = (b-a)/(d-c) := by
  rw [show (s+b*t)-(s+a*t) = (b-a)*t by ring,
    show (s+d*t)-(s+c*t) = (d-c)*t by ring]
  field_simp

assert_no_sorry overlap
assert_no_sorry unique_offsets
assert_no_sorry one_turn
assert_no_sorry seven
assert_no_sorry reference_ratio
assert_no_sorry interval_ratio

end ReciprocalSeamV4.DialClock
