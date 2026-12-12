import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Scalar identities after projection onto the measured electric drives. -/
namespace ReciprocalSeam.PumpClock
set_option autoImplicit false

/-- Split the four increments using half of each same-round cross term.
A=a'Fa, U=(PLa)'Fb, V=a'FPLb, Y=a'Fd, D=d'Fd. -/
theorem four (A U V Y D m n : ℝ) :
    (81*A + 9*U + (-81*A - 9*V - 9*m*Y + 9*m*Y + m^2*D) +
      n*(4*m/3+n)*D) / 36 =
    (m^2 + 4*m*n/3 + n^2)*D/36 + (U-V)/4 := by ring

theorem tickets : ∀ m n : ℝ,
    ((m=57 ∧ n= -57) ∨ (m=57 ∧ n= -19) ∨ (m=19 ∧ n= -57)) →
    (m^2 + 4*m*n/3 + n^2)*12/36 = 722 := by
  intro m n h
  rcases h with ⟨rfl,rfl⟩|⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> ring

theorem reverse_orders (a b j : ℝ) :
    (a + (b+2*j) = (a+2*j) + b) ∧ ((b+2*j)+b)/2 = b+j := by
  constructor <;> ring

theorem incoming (outer retained : ℝ)
    (lo : 256 < outer) (hi : retained < 815) :
    31*retained/100 < outer := by linarith

/-- The same fraction holds throughout the convex interval between the two
meters when the quadratic comparison gives 722 on each side of the account. -/
theorem common_fraction (outer retained t : ℝ)
    (lo : 256 < outer) (hi : retained < 815) (a : 0 ≤ t) (b : t ≤ 1) :
    31*((1-t)*722 + t*retained)/100 < (1-t)*722 + t*outer := by
  have h := incoming outer retained lo hi
  rcases a.eq_or_lt with hz | ht
  · rw [← hz]
    norm_num
  · linarith [mul_lt_mul_of_pos_right h ht]

assert_no_sorry common_fraction
assert_no_sorry four
assert_no_sorry tickets
assert_no_sorry reverse_orders
assert_no_sorry incoming
end ReciprocalSeam.PumpClock
