import Mathlib.Tactic

namespace OPH.MamenasVisser.JointMeters

def bracket {A : Type*} [Ring A] (x y : A) : A := x*y-y*x

theorem joint_commutator {A : Type*} [Ring A] {h x y : A}
    (hx : Commute h x) (hy : Commute h y) : Commute h (bracket x y) :=
  (hx.mul_right hy).sub_right (hy.mul_right hx)

theorem joint_second_commutator {A : Type*} [Ring A] {h x y : A}
    (hx : Commute h x) (hy : Commute h y) : Commute h (bracket x (bracket x y)) :=
  joint_commutator hx (joint_commutator hx hy)

/-- Disjoint spectator generators commute, so overlapping seam logarithms isolate their common site. -/
theorem at_shared_site {A : Type*} [Ring A] (a b c d : A)
    (hac : Commute a c) (had : Commute a d) (hbd : Commute b d) :
    bracket (a+b) (c+d) = bracket b c := by
  have h₁ := hac.eq
  have h₂ := had.eq
  have h₃ := hbd.eq
  simp only [bracket, add_mul, mul_add, h₁, h₂, h₃]
  abel

/-- Positive probability of a tagged interchange forces a passive meter to give
the same mean on the two definite input words. -/
theorem interchange_preserves_value {p v w : ℝ} (hp : p ≠ 0)
    (h : v = (1-p)*v+p*w) : v=w := by
  have hzero : p*(v-w)=0 := by linarith
  exact sub_eq_zero.mp ((mul_eq_zero.mp hzero).resolve_left hp)

end OPH.MamenasVisser.JointMeters
