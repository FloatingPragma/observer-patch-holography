import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! This concerns calibrated, unwrapped additive rates above vacancy. It
neither imports a matter clock nor prices a reference. -/
namespace ReciprocalSeam.Row02.Reference

structure Rates where
  colour : ℝ
  weak : ℝ
  pair : ℝ

def same (x y : Rates) : Prop :=
  x.weak - x.colour = y.weak - y.colour ∧
  2 * x.weak - x.pair = 2 * y.weak - y.pair

/-- Exact ambiguity when both conditional rate differences are resolved. -/
theorem same_iff (x y : Rates) : same x y ↔
    ∃ k : ℝ, y.colour = x.colour + k ∧ y.weak = x.weak + k ∧ y.pair = x.pair + 2*k := by
  constructor
  · rintro ⟨h, g⟩
    refine ⟨y.weak - x.weak, ?_, ?_, ?_⟩ <;> linarith
  · rintro ⟨k, hc, hw, hd⟩
    unfold same
    constructor <;> linarith

def bill (a b d : ℝ) (x : Rates) := a * x.colour + b * x.weak + d * x.pair

theorem change (a b d : ℝ) (x y : Rates) (h : same x y) :
    bill a b d y - bill a b d x = (a + b + 2*d) * (y.weak - x.weak) := by
  obtain ⟨k, hc, hw, hd⟩ := (same_iff x y).mp h
  unfold bill
  rw [hc, hw, hd]
  ring

/-- A third independent linear measurement fixes the weak price exactly
when it has nonzero sensitivity to the residual offset. -/
theorem independent_iff (a b d : ℝ) :
    (∀ x y, same x y → bill a b d x = bill a b d y → x.weak = y.weak) ↔
    a + b + 2*d ≠ 0 := by
  constructor
  · intro h zero
    have eq := h ⟨0,0,0⟩ ⟨1,1,2⟩ (by norm_num [same]) (by
      simp only [bill]
      linarith)
    norm_num at eq
  · intro nz x y h e
    have hz := change a b d x y h
    rw [e, sub_self, eq_comm, mul_eq_zero] at hz
    exact (sub_eq_zero.mp (hz.resolve_left nz)).symm

/-- The three colours and one double carry five loads in all. -/
theorem neutral_recovery (x : Rates) :
    (bill 3 0 1 x + 3 * (x.weak - x.colour) + (2*x.weak - x.pair)) / 5 =
    x.weak := by
  unfold bill
  ring

/-- Nonzero net stock changes preserving additive hypercharge are
multiples of the three-colour, two-weak group. -/
theorem neutral_change (c w : ℤ) (balance : 2*c = 3*w) :
    ∃ k : ℤ, c = 3*k ∧ w = 2*k ∧ c+w = 5*k := by
  refine ⟨c-w, ?_, ?_, ?_⟩ <;> linarith

assert_no_sorry neutral_recovery
assert_no_sorry neutral_change
assert_no_sorry same_iff
assert_no_sorry independent_iff
end ReciprocalSeam.Row02.Reference
