import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Util.AssertNoSorry

/-! Two return probabilities with calibrated gains. The unknowns x,y are
the two signed exchange readings. All formulas use one port. The phase
and Gaussian response, and the bounds on the gains, are checked separately. -/
namespace OPH.RimExterior
noncomputable section

def read (a b x y : ℝ) := a*x + b*y

def work (a b c d r s : ℝ) :=
  -((d-c)*r + (a-b)*s)/(2*(a*d-b*c))

theorem recover (a b c d x y : ℝ) (det : a*d-b*c ≠ 0) :
    work a b c d (read a b x y) (read c d x y) = -(x+y)/2 := by
  unfold work read
  apply (div_eq_div_iff (mul_ne_zero two_ne_zero det) two_ne_zero).mpr
  ring

/-- A second quadrature of the response directly weighs changes of work
when the weak optical coefficient vanishes. -/
theorem dark (a b x y : ℝ) (hz : x+16*y=0) :
    read a b x y = (b-16*a)*y ∧ -(x+y)/2 = 15*y/2 := by
  unfold read
  rw [show x = -16*y by linarith]
  constructor <;> ring

/-- Increasing work and preserving work can both increase the return.
No common conversion of the *raw* return slope into area balances both.
Applies also after summing a fixed positive combination of such slopes. -/
theorem calibration (a b t u β : ℝ) (hab : b > a) (ht : 0 < t)
    (hu : 0 < u) (hb : 0 < β) :
    ¬ ∃ k : ℝ, k * read a b (-t) t = 0 ∧
      k * read a b (-16*u) u + β*(15*u/2) = 0 := by
  rintro ⟨k, h, h'⟩
  have hpos : 0 < read a b (-t) t := by
    unfold read
    nlinarith [mul_pos (sub_pos.mpr hab) ht]
  have hk : k = 0 := (mul_eq_zero.mp h).resolve_right hpos.ne'
  rw [hk, zero_mul, zero_add] at h'
  have hnon : 0 < β * (15*u/2) := mul_pos hb (by linarith)
  exact hnon.ne' h'

/-- The same two source changes suffice to check any independent
linear boundary calibration. Units absorb the entropy per proper area. -/
theorem two_tests (a b t u β : ℝ) (ht : t ≠ 0) (hu : u ≠ 0)
    (he : read a b (-t) t = 0)
    (hd : read a b (-16*u) u + β*(15*u/2) = 0) :
    ∀ x y : ℝ, read a b x y + β*(-(x+y)/2) = 0 := by
  unfold read at *
  have h : (b-a)*t=0 := by linarith
  have heq := sub_eq_zero.mp ((mul_eq_zero.mp h).resolve_right ht)
  rw [heq] at hd
  have j : (a-β/2)*u=0 := by linarith
  have hj := sub_eq_zero.mp ((mul_eq_zero.mp j).resolve_right hu)
  intro x y
  rw [heq, hj]
  ring

assert_no_sorry recover
assert_no_sorry dark
assert_no_sorry calibration
assert_no_sorry two_tests
end
end OPH.RimExterior
