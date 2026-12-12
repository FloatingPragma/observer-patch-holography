import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Reversal of two symmetric transfer windows and removal of two star gradients. -/
namespace ReciprocalSeam.NeutralStar
set_option autoImplicit false

/-- The two paths interfere through whatever kernel the incident field supplies.
The kernel need not be symmetric. Its equality in both preparations is essential. -/
theorem reverse {R I : Type*} [CommSemiring R] (states : Finset I)
    (u v ub vb k : I → I → R) (a b : I)
    (hu : ∀ i j, u i j = u j i) (hv : ∀ i j, v i j = v j i)
    (hub : ∀ i j, ub i j = ub j i) (hvb : ∀ i j, vb i j = vb j i) :
    (∑ i ∈ states, ∑ j ∈ states, u i a * v b i * ub j a * vb b j * k i j) =
    (∑ i ∈ states, ∑ j ∈ states, v i b * u a i * vb j b * ub a j * k i j) := by
  apply Finset.sum_congr rfl
  intro i _
  apply Finset.sum_congr rfl
  intro j _
  rw [hu i a, hv b i, hub j a, hvb b j]
  ring

theorem projection (a b c d e : ℝ) :
    let g := -a-b-c
    let h := c-d-e
    let p := (3*g+h)/8
    let q := (g+3*h)/8
    8*((a+p)^2+(b+p)^2+(c+p-q)^2+(d+q)^2+(e+q)^2) =
      8*(a^2+b^2+c^2+d^2+e^2)-3*g^2-2*g*h-3*h^2 := by
  dsimp
  ring

assert_no_sorry reverse
assert_no_sorry projection
end ReciprocalSeam.NeutralStar
