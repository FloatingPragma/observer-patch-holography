import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-! Reconstruction on the four measured rim pairs. Coordinates are
outward changes in electric thirds on matched preparations. -/

namespace ReciprocalSeam.Listeners

/-- Use only the first three independent comparisons to infer the writes.
The separate fourth comparison checks orientation and aperture closure. -/
theorem read_writes (x y z a b c d : ℝ) (ha : a = x/9) (hb : b = (y-x)/9)
    (hc : c = z/18) (hd : d = -(y+z)/9) :
    x = 9*a ∧ y = 9*(a+b) ∧ z = 18*c ∧ d = -a-b-2*c := by
  constructor
  · linarith
  constructor
  · linarith
  constructor <;> linarith

/-- Each recovered write is within half the three-third spacing of the
sharp alternatives. The unrestricted reconstruction needs no spacing. -/
theorem resolution (x y z a b c : ℝ)
    (ha : |a - x/9| < 1/12) (hb : |b - (y-x)/9| < 1/12)
    (hc : |c - z/18| < 1/12) :
    |9*a-x| < 3/2 ∧ |9*(a+b)-y| < 3/2 ∧ |18*c-z| < 3/2 := by
  simp only [abs_lt] at *
  constructor
  · constructor <;> linarith
  constructor <;> constructor <;> linarith

/-- Once field records agree, every later comparison also agrees for
a common deterministic continuation using only those field records.
A stock-dependent repair need not have this property. -/
theorem identical_continuations {F A : Type*} (step : ℕ → F → F) (read : ℕ → F → A)
    (s t : ℕ → F) (initial : s 0 = t 0)
    (hs : ∀ n, s (n+1) = step n (s n)) (ht : ∀ n, t (n+1) = step n (t n)) :
    ∀ n, read n (s n) = read n (t n) := by
  intro n
  apply congrArg (read n)
  induction n with
  | zero => exact initial
  | succ n ih => rw [hs, ht, ih]

end ReciprocalSeam.Listeners
