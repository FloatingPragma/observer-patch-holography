import Mathlib.Tactic

namespace OPH.MamenasVisser.ConservedCharge

open Matrix

/-- Coordinate rotation generators in a frame adapted to two nonparallel axes. -/
def spinX : Matrix (Fin 3) (Fin 3) ℂ := !![0, 0, 0; 0, 0, -1; 0, 1, 0]
def spinZ : Matrix (Fin 3) (Fin 3) ℂ := !![0, -1, 0; 1, 0, 0; 0, 0, 0]

theorem two_axis_commutant (A : Matrix (Fin 3) (Fin 3) ℂ)
    (hx : A * spinX = spinX * A) (hz : A * spinZ = spinZ * A) :
    ∀ i j : Fin 3, A i j = if i = j then A 0 0 else 0 := by
  have x (i j : Fin 3) := congrFun (congrFun hx i) j
  have z (i j : Fin 3) := congrFun (congrFun hz i) j
  have x01 := x 0 1
  have x02 := x 0 2
  have x10 := x 1 0
  have x12 := x 1 2
  have x20 := x 2 0
  have z01 := z 0 1
  have z02 := z 0 2
  have z20 := z 2 0
  simp [spinX, spinZ, Matrix.mul_apply, Fin.sum_univ_three] at x01 x02 x10 x12 x20 z01 z02 z20
  intro i j
  fin_cases i <;> fin_cases j <;> simp_all

/-- Adding the commutator part of a booked rotation cannot cancel a difference
of neighbour vectors. The cross product is perpendicular to that difference. -/
theorem axis_difference_dot (x y z a b c t : ℝ) :
    x * (x + t*(b*z-c*y)) + y * (y + t*(c*x-a*z)) +
    z * (z + t*(a*y-b*x)) = x^2 + y^2 + z^2 := by ring

/-- A shared nonzero longitudinal projection makes two parallel axes equal. -/
theorem proportionality_factor (d k : ℝ) (hd : d ≠ 0) (h : d = k*d) : k = 1 := by
  apply mul_right_cancel₀ hd
  simpa using h.symm

/-- A context-independent additive charge on independent preparations must
conserve each local mean if both local changes vanish on their stationary hosts. -/
theorem additive_conservation {α β : Type*} (f : α → ℝ) (g : β → ℝ)
    (a₀ : α) (b₀ : β) (ha : f a₀ = 0) (hb : g b₀ = 0)
    (h : ∀ a b, f a + g b = 0) : (∀ a, f a = 0) ∧ (∀ b, g b = 0) := by
  exact ⟨fun a => by simpa [hb] using h a b₀, fun b => by simpa [ha] using h a₀ b⟩

end OPH.MamenasVisser.ConservedCharge
