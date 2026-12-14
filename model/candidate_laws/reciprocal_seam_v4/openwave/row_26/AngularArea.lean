import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Intervals
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Scalar implications for spherical shells in a rest slice.
The angular radius, matched proper volume and radial gains are independent
geometric inputs. The derivative identity below is a hypothesis. -/

namespace ReciprocalSeam.AngularArea

/-- Each vᵢ is proper shell volume, gᵢ the volume mean of dr/dℓ on it.
The shell law is the integral of 4πr² dr, with p standing for π. -/
theorem shells {n : ℕ} {p V u : ℝ} (r v g : ℕ → ℝ)
    (centre : r 0 = 0)
    (gain : ∀ i < n, 4*p*(r (i+1)^3 - r i^3) = 3*(v i*g i))
    (average : V*u = ∑ i ∈ Finset.range n, v i*g i) :
    4*p*r n^3 = 3*V*u := by
  rw [mul_assoc (3 : ℝ) V u, average]
  clear average
  induction n with
  | zero => simp [centre]
  | succ n ih =>
    rw [Finset.sum_range_succ]
    have prev := ih (fun i hi => gain i (Nat.lt_succ_of_lt hi))
    have last := gain n (Nat.lt_succ_self n)
    linear_combination prev + last

/-- Eliminate the angular radius without selecting a cube root. -/
theorem cube {p V u A r : ℝ} (radius : 4*p*r^3 = 3*V*u)
    (area : A = 4*p*r^2) : A^3 = 36*p*V^2*u^2 := by
  rw [area]
  calc
    _ = 4*p*(4*p*r^3)^2 := by ring
    _ = _ := by rw [radius]; ring

/-- With a = dA and du = d⟨dr/dℓ⟩ at fixed volume, cancel A² on
nondegenerate balls. The identity also holds when A vanishes. -/
theorem slope {p V u A a du : ℝ} (hp : 0 < p) (hV : 0 < V)
    (cubic : A^3 = 36*p*V^2*u^2)
    (fixed : 3*A^2*a = 72*p*V^2*u*du) :
    3*u*a = 2*A*du := by
  by_cases hA : A = 0
  · have hu : u = 0 := by
      by_contra h
      have pos : 0 < 36*p*V^2*u^2 :=
        mul_pos (mul_pos (mul_pos (by norm_num) hp) (pow_pos hV 2)) (sq_pos_of_ne_zero h)
      rw [← cubic, hA] at pos
      norm_num at pos
    rw [hu,hA]
    ring
  apply mul_left_cancel₀ (pow_ne_zero 2 hA)
  linear_combination u * fixed - 2 * du * cubic

/-- At u = 1 use the preceding slope and the area of a ball of radius
jL. The same coefficient η and length L are required on all regions.
The scalar b stands for ln 2. -/
theorem stationarity {p j L η b D s A a du κ : ℝ}
    (hp : 0 < p) (hj : 0 < j) (hL : 0 < L) (hη : 0 < η)
    (area : A = 4*p*(j*L)^2) (tangent : 3*1*a = 2*A*du)
    (inside : s = b*D/(2400*j)) (scale : κ = b/(2400*8*p*η*L^2)) :
    s + η*a = 0 ↔ -du*j^3 = 3*κ*D := by
  rw [area] at tangent
  have ha : a = 2*(4*p*(j*L)^2)*du/3 := by
    linear_combination tangent / 3
  rw [ha, inside, scale]
  field_simp
  constructor <;> intro h <;> linear_combination -h

/-- A nonzero reference D eliminates the common gain from a held test.
The held D' is allowed to vanish. -/
theorem held {j k du dv κ D D' : ℝ} (hD : D ≠ 0)
    (reference : -du*j^3 = 3*κ*D) :
    -dv*k^3 = 3*κ*D' ↔ (-dv*k^3)*D = (-du*j^3)*D' := by
  rw [reference, mul_right_comm (3*κ) D D']
  exact (mul_left_inj' hD).symm

assert_no_sorry shells
assert_no_sorry cube
assert_no_sorry slope
assert_no_sorry stationarity
assert_no_sorry held

end ReciprocalSeam.AngularArea
