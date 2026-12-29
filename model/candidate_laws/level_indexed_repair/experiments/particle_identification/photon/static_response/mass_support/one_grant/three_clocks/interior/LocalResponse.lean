import Mathlib.Tactic

namespace OPH.RingLocalResponse

variable {K : Type*} [Field K]

def minor (a b c : Fin 3 → K) : K :=
  a 0 * (b 1 * c 2 - b 2 * c 1) -
  a 1 * (b 0 * c 2 - b 2 * c 0) +
  a 2 * (b 0 * c 1 - b 1 * c 0)

/-- Every remote column satisfies the same homogeneous local equation.
    This also applies over a field of rational transfer functions. -/
theorem local_minor (a b c : Fin 3 → K) {p q r : K}
    (nonzero : p ≠ 0 ∨ q ≠ 0 ∨ r ≠ 0)
    (eqn : ∀ j, p * a j + q * b j + r * c j = 0) : minor a b c = 0 := by
  rcases nonzero with hp | hq | hr
  · have product : p * minor a b c = 0 := by
      unfold minor
      linear_combination (b 1*c 2-b 2*c 1)*(eqn 0) +
        (b 2*c 0-b 0*c 2)*(eqn 1) + (b 0*c 1-b 1*c 0)*(eqn 2)
    exact (mul_eq_zero.mp product).resolve_left hp
  · have product : q * minor a b c = 0 := by
      unfold minor
      linear_combination (a 2*c 1-a 1*c 2)*(eqn 0) +
        (a 0*c 2-a 2*c 0)*(eqn 1) + (a 1*c 0-a 0*c 1)*(eqn 2)
    exact (mul_eq_zero.mp product).resolve_left hq
  · have product : r * minor a b c = 0 := by
      unfold minor
      linear_combination (a 1*b 2-a 2*b 1)*(eqn 0) +
        (a 2*b 0-a 0*b 2)*(eqn 1) + (a 0*b 1-a 1*b 0)*(eqn 2)
    exact (mul_eq_zero.mp product).resolve_left hr

end OPH.RingLocalResponse
