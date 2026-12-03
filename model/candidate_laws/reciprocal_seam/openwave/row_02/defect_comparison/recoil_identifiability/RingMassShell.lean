import Mathlib.Tactic

/-! A clock on a homogeneous circuit reads K(k)=1−cos(k). Set a=K(k).
Cosine doubling and tripling give K(2k)=4a−2a² and K(3k)=9a−12a²+4a³.
For translation momentum proportional to mode number, the putative squared
momentum energies are s, 4s and 9s with one unknown common normalization. -/

namespace ReciprocalSeam.RingMassShell

theorem higher_mode_misses_shell (a rest s : ℝ)
    (pos : 0 < a) (range : a < 3/2)
    (first : a^2 + 2*rest*a = s)
    (second : (4*a-2*a^2)^2 + 2*rest*(4*a-2*a^2) = 4*s) :
    (9*a-12*a^2+4*a^3)^2 + 2*rest*(9*a-12*a^2+4*a^3) < 9*s := by
  have factor : (4*a^2)*(rest-(3-4*a+a^2)) = 0 := by
    linear_combination 4*first-second
  have fixed_rest : rest = 3-4*a+a^2 :=
    sub_eq_zero.mp ((mul_eq_zero.mp factor).resolve_left (by positivity))
  have residual : 9*s - ((9*a-12*a^2+4*a^3)^2 + 2*rest*(9*a-12*a^2+4*a^3))
      = 8*a^3*(2-a)^2*(3-2*a) := by rw [← first,fixed_rest]; ring
  have h1 : 0 < 2-a := by linarith
  have h2 : 0 < 3-2*a := by linarith
  apply sub_pos.mp
  rw [residual]
  positivity

end ReciprocalSeam.RingMassShell
