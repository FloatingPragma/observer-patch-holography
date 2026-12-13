import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Util.AssertNoSorry

/-! Finite algebra for the field price on a returned-charge experiment.
The physical inputs are the oriented field step, its bracket, the
coherent fringe law and an unwrapped phase on a common preparation.
The theorems do not supply these inputs or identify a matter rest mass. -/

namespace ReciprocalSeam.Influence

noncomputable section

def Q (d x z : ℝ) := x^2 + z^2 - d*x*z

theorem free (d x z : ℝ) :
    Q d (x + d*(z-d*x)) (z-d*x) = Q d x z := by
  unfold Q
  ring

/-- The first arm starts one count earlier. The complex overlap has
    the oriented symplectic product of the early and late displacements. -/
theorem delay (h κ s x z : ℝ) (hk : κ ≠ 0) (hs : s ≠ 0) :
    ((x+h*s*(z-h*s*x))*z - (z-h*s*x)*x)/(2*κ*s) =
    h/(2*κ) * Q (h*s) x z := by
  unfold Q
  field_simp
  ring

theorem total {ι : Type} (m : Finset ι) (h κ : ℝ) (s x z : ι → ℝ)
    (hk : κ ≠ 0) (hs : ∀ i ∈ m, s i ≠ 0) :
    (∑ i ∈ m, ((x i+h*s i*(z i-h*s i*x i))*z i -
      (z i-h*s i*x i)*x i)/(2*κ*s i)) =
    h/(2*κ) * ∑ i ∈ m, Q (h*s i) (x i) (z i) := by
  rw [Finset.mul_sum]
  exact Finset.sum_congr rfl (fun i hi => delay h κ (s i) (x i) (z i) hk (hs i hi))

/-- A one-count excursion out and back leaves this displacement on a mode. -/
theorem pulse (d j : ℝ) : Q d (-d^2*j) (-d*j) = d^2*j^2 := by
  unfold Q
  ring

/-- A response derivative on an ordered pair of exposures. The variables
    x and y are bra and ket occupations, a early and b late. -/
theorem causal (xa xb ya yb k : ℝ) :
    k*(ya*yb-xa*xb) + k*(xa*yb-xb*ya) = k*(xa+ya)*(yb-xb) := by
  ring

/-- Arbitrary repeatable phase per arm cancels in the oriented triangle. -/
theorem phases (a b c ω : ℝ) :
    ((c-b)+ω) + (b-a) - (c-a) = ω := by
  ring

/-- At a sharp jump, the local source sees the field from both
    sides of the preceding step. The last term telescopes on return. -/
theorem jump (y prev old new : ℝ) :
    (y+new)^2 - (y+old)^2 - (y-prev)*(new-old) =
    (new-old)*(y+prev) + (new^2-old^2) := by
  ring

/-- On one normalized axis the means are taken around the intended target.
n is the mean occupation and a,b are the unknown pair moments. -/
theorem threeStops (c s n a b : ℝ) (hc : c^2 + s^2 = 1) :
    let v := 1 + 2*n
    let u := c^2 - s^2
    let w := 2*c*s
    let v₀ := v + 2*a
    let v₁ := v + 2*(u*a-w*b)
    let v₂ := v + 2*((u^2-w^2)*a-2*u*w*b)
    v₀ + (2 - 4*c^2)*v₁ + v₂ = 4*s^2*(1 + 2*n) := by
  dsimp
  have he : s^2 = 1-c^2 := by rw [← hc]; ring
  ring_nf
  simp only [show s^4 = (s^2)^2 by ring, show s^3 = s^2*s by ring, he]
  ring

/-- Two copies with the same first two normalized variances and
    opposite symmetrized cross term have distinct third readings. -/
theorem contrast (c : ℝ) :
    (4*c^2+1-4*c*(-c)) - (4*c^2+1-4*c*c) = 8*c^2 := by
  ring

assert_no_sorry threeStops
assert_no_sorry contrast
assert_no_sorry free
assert_no_sorry delay
assert_no_sorry total
assert_no_sorry pulse
assert_no_sorry causal
assert_no_sorry phases
assert_no_sorry jump

end
end ReciprocalSeam.Influence
