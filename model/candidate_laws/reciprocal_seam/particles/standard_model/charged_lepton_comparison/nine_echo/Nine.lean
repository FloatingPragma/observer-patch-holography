import Mathlib.Tactic

namespace ReciprocalSeam.NineEcho

/-- Four times electric work on a paired chain.
Its successive flows in whole charge units are 1+u, l copies of u+v, and v. -/
def pair (l u v : ℚ) := (1+u)^2 + l*(u+v)^2 + v^2

def count (x : Fin 10 → ℚ) :=
  x 0+x 1+x 2+x 3+x 4+x 5+x 6+x 7+x 8+x 9

/-- Four times work on the five main, four auxiliary and seven single chains. -/
def bridges (x : Fin 10 → ℚ) :=
  pair 2 (x 0) (x 1) + pair 2 (x 2) (x 3) +
  pair 3 (x 5) (x 6) + pair 3 (x 7) (x 8) + pair 2 (x 9) (x 4) +
  pair 1 (x 9) (1-x 5) + pair 1 (1-x 9) (x 6) +
  pair 1 (x 9) (1-x 7) + pair 1 (1-x 9) (x 8) +
  2*(x 1)^2 + 2*(x 3)^2 + 2*(x 4)^2 + (x 5)^2 + (x 7)^2 +
  3*(1-x 6)^2 + 3*(1-x 8)^2

def work (x : Fin 10 → ℚ) :=
  13 + x 0*x 1 + x 2*x 3 + 3/2 * (x 5*x 6+x 7*x 8) +
  x 9*(1+x 4-(x 5+x 6+x 7+x 8)/2)

set_option maxHeartbeats 1000000 in
theorem reduction (x : Fin 10 → ℚ) (h : ∀ i, (x i)^2 = x i)
    (five : count x = 5) : bridges x / 4 = work x := by
  unfold bridges pair work
  unfold count at five
  linear_combination 5/4*five + 3/4*h 0 + 5/4*h 1 + 3/4*h 2 + 5/4*h 3 + 5/4*h 4 +
    7/4*h 5 + 9/4*h 6 + 7/4*h 7 + 9/4*h 8 + 11/4*h 9

theorem charged (x : Fin 10 → ℚ) (outside : x 9 = 0) :
    work x = 13 + x 0*x 1 + x 2*x 3 + 3/2 * (x 5*x 6+x 7*x 8) := by
  simp [work,outside]

/-- Complementing all nine tips and the probe changes the charged cut
while leaving the measured bridge work unchanged. -/
theorem same_neutral (x : Fin 10 → ℚ) (five : count x = 5) :
    work (fun i => 1-x i) = work x := by
  unfold work
  unfold count at five
  linear_combination -five

theorem affine_obstruction (offset gain : ℚ) (positive : gain ≠ 0) :
    (offset + 14*gain - (offset+13*gain)) /
       (offset + (29/2)*gain - (offset+13*gain)) = 2/3 := by
  rw [show offset + (29/2)*gain - (offset+13*gain) = (3/2)*gain by ring]
  field_simp
  ring

/-- One entry in the support of each known tag determines its coefficient.
The stacked comparison tested on the remaining 123 columns is injective. -/
theorem only_three {V W : Type*} [AddCommGroup V] [Module ℂ V]
    [AddCommGroup W] [Module ℂ W]
    (T : V →ₗ[ℂ] W) (p q r : V →ₗ[ℂ] ℂ) (a b c : V)
    (ta : T a = 0) (tb : T b = 0) (tc : T c = 0)
    (pa : p a = 1) (pb : p b = 0) (pc : p c = 0)
    (qa : q a = 0) (qb : q b = 1) (qc : q c = 0)
    (ra : r a = 0) (rb : r b = 0) (rc : r c = 1)
    (restricted : ∀ v, T v = 0 → p v = 0 → q v = 0 → r v = 0 → v = 0)
    (v : V) (ok : T v = 0) : v = p v • a + q v • b + r v • c := by
  apply sub_eq_zero.mp
  apply restricted
  · simp [ok,ta,tb,tc]
  · simp [pa,pb,pc]
  · simp [qa,qb,qc]
  · simp [ra,rb,rc]

end ReciprocalSeam.NineEcho
