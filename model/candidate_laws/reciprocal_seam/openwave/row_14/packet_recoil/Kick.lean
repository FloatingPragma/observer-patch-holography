import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

set_option autoImplicit false

namespace ReciprocalSeam.PacketRecoil

/-- Among nine equiprobable placements of a fixed rank, six carry
colour. The other three exchange their weak counts across classes. -/
theorem weak_gap (colour lower : ℝ) (f : lower < 1) :
    (6*colour + 1 + 2*lower)/9 < (6*colour + 2 + lower)/9 := by
  linarith

/-- A common kick on the nine load records equals an opposite phase
on the missing position, up to an unobservable scalar. -/
theorem missing_position (k h : ℝ) :
    k * ((45-h)/9) = 5*k - (k/9)*h := by ring

/-- Compression to a supported preparation does not change the
linear displacement term. Relative cubic errors still allow the gap. -/
theorem finite_gap (n p t x y e : ℝ)
    (a : x ≤ n*t+e) (b : p*t-e ≤ y)
    (margin : 2*e < (p-n)*t) : x < y := by
  linarith

/-- The ordered charge record can affect cubic recoil even at equal
linear recoil. Here r bounds both fifth-order contributions together. -/
theorem cubic_control (x y a b r : ℝ)
    (bound : (a-b)-r ≤ x-y) (gap : b+r < a) : y < x := by
  linarith

/-- The first two nonzero kick sizes on a positive shell determine a
single coefficient multiplying the square of the energy scale. -/
theorem shell_constraint (A k l u v w : ℝ)
    (one : A*k*(A*k+w)=u) (two : A*l*(A*l+w)=v) :
    k*v-l*u=A^2*k*l*(l-k) := by
  rw [← one, ← two]
  ring

/-- Same two momenta, same propagation speed, different positive
kinetic scales cannot obey both exact shell constraints. -/
theorem incompatible (A B k l u v : ℝ)
    (pos : 0 < A) (larger : A < B) (first : 0 < k) (held : k < l)
    (a : k*v-l*u=A^2*k*l*(l-k)) (b : k*v-l*u=B^2*k*l*(l-k)) : False := by
  have h : A^2 < B^2 := by nlinarith
  have h₁ := mul_lt_mul_of_pos_right h first
  have h₂ := mul_lt_mul_of_pos_right h₁ (lt_trans first held)
  have h₃ := mul_lt_mul_of_pos_right h₂ (sub_pos.mpr held)
  linarith

end ReciprocalSeam.PacketRecoil
