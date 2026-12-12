import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Algebra of the cold release and the round shell. The continuum kernel,
calibration and angular moments in NOTE.md are inputs. -/
namespace ReciprocalSeam.Cold
noncomputable section
set_option autoImplicit false

theorem corner (m₂ m₄ t : ℝ) (h : m₂ = 3) (k : m₄ = 9/4) :
    (3*m₄-5*m₂/2)/4 + t*(3*m₄/2-m₂) = -3*(1-2*t)/16 := by
  rw [h,k]
  ring

theorem motion (S D t A F Jinv : ℝ) (offset : S*t = 3*D)
    (signal : A = F*Jinv*(S/6)*(-3*(1-2*t)/16)*2) :
    A = -F*(S-6*D)*Jinv/16 := by
  rw [signal]
  linear_combination F*Jinv/8 * offset

/-- Broad cap limit of motion versus the price estimate. -/
theorem broad (F Jinv : ℝ) (hf : 0 < F) (hj : 0 < Jinv) :
    -(F^3)*6*Jinv/16 = -F * (F^2*(3/2)^2*Jinv/6) ∧
    0 < F^2*(3/2)^2*Jinv/6 := by
  constructor
  · ring
  · exact div_pos (mul_pos (mul_pos (pow_pos hf 2)
      (pow_pos (by norm_num : (0:ℝ) < 3/2) 2)) hj) (by norm_num)

/-- Radial and tangential squared lengths change by u/r, v/r.
After boundary subtraction only u survives with factor one half. -/
theorem shell (a b u v : ℝ) :
    (b-a)*((u+2*v)*a+(u+2*v)*b)/2 - (b^2*v-a^2*v) =
      (b^2-a^2)*(u/2) := by ring

assert_no_sorry corner
assert_no_sorry motion
assert_no_sorry broad
assert_no_sorry shell

end
end ReciprocalSeam.Cold

namespace ReciprocalSeam.Cold
noncomputable section
set_option autoImplicit false

/-- The radial fluctuation ratio reuses the radial squared length.
An independent rate would still have to survive rotating the instrument. -/
theorem rate (u v δe radial rotated : ℝ)
    (first : radial = (δe-u)/2)
    (second : rotated = (δe-(u+3*v)/4)/2) :
    radial+u/2 = δe/2 ∧ radial-rotated = 3*(v-u)/8 := by
  rw [first,second]
  constructor <;> ring

/-- In static coordinates shared with the undisturbed pilot, the light
cone determines a conformal metric. An inward static mass has the opposite
lapse variation. The three equalities admit no nonzero mass. -/
theorem cone (u ν μ : ℝ)
    (radial : u/2-ν=0) (survey : μ=u/2) (clock : ν= -μ) : μ=0 := by
  linear_combination (radial + survey + clock)/2

/-- Even allowing bounded mismatches, the radial cone, volume and lapse
errors must cover twice the claimed mass. -/
theorem tolerance (u ν μ ec ev et : ℝ) (coneErr : u/2-ν ≤ ec)
    (volErr : μ-u/2 ≤ ev) (timeErr : ν+μ ≤ et) :
    2*μ ≤ ec+ev+et := by linarith

assert_no_sorry rate
assert_no_sorry cone
assert_no_sorry tolerance

end
end ReciprocalSeam.Cold

namespace ReciprocalSeam.Cold
noncomputable section
set_option autoImplicit false

/-- In the three uniform sectors an upward transfer x from lowest to
middle and y from middle to highest has the following change in work
and in the active electric term. A direct jump uses x=y. -/
theorem upward (s h x y : ℝ) (hs : 1 < s) (hh : h*s = 1)
    (hx : 0 ≤ x) (hy : 0 ≤ y) :
    let work := (s+1)*x/2+(s-1)*y/2
    let active := (s-h)*(x+y)/2
    (1-h)*work ≤ active ∧ active ≤ (1+h)*work := by
  have hp : 0 < h := by
    by_contra! bad
    nlinarith [mul_nonpos_of_nonpos_of_nonneg bad (show 0 ≤ s by linarith)]
  have ha : 0 < 1-h := by nlinarith
  dsimp
  constructor
  · have r := mul_nonneg ha.le hy
    linear_combination -((x+y)/2) * hh + r
  · have r := mul_nonneg (show 0 ≤ 1+h by linarith) hx
    linear_combination -((x+y)/2) * hh + r

/-- The mean energy of this endpoint lottery equals that of the middle
line. Its active electric term is positive for 0 < h < 1. -/
theorem sameMean (s h : ℝ) (hh : h*s=1) :
    (1-h)/2*((33-s)/2)+(1+h)/2*((33+s)/2) = 17 ∧
    (1-h)/2*(-(s-h)/2)+(1+h)/2*((s-h)/2) = (1-h^2)/2 := by
  constructor <;> linear_combination hh/2

assert_no_sorry upward
assert_no_sorry sameMean
end
end ReciprocalSeam.Cold

namespace ReciprocalSeam.Cold
noncomputable section
set_option autoImplicit false

/-- Each variable charge contact contributes its odd probability,
including its constant half. The reference log odds agree. -/
theorem bits (l r l' r' D D' β : ℝ)
    (base : l+r = 1+D) (other : l'+r' = 1+D') :
    β*(l'-l)+β*(r'-r) = β*(D'-D) := by
  linear_combination β * other - β * base

/-- A fixed bank of bits at fixed gain cannot supply a nonzero compact
source first law at three enclosing radii, even for a signed contrast.
The radial second moment and total energy are left arbitrary. -/
theorem threeRadii (a b c s k j : ℝ) (ab : a ≠ b) (bc : b ≠ c) (ca : c ≠ a)
    (A : a*s = a^2*k+j) (B : b*s = b^2*k+j) (C : c*s = c^2*k+j) :
    s=0 := by
  have zero : (a-b)*(b-c)*(c-a)*s=0 := by
    linear_combination (b^2-c^2)*A+(c^2-a^2)*B+(a^2-b^2)*C
  exact (mul_eq_zero.mp zero).resolve_left (mul_ne_zero
    (mul_ne_zero (sub_ne_zero.mpr ab) (sub_ne_zero.mpr bc)) (sub_ne_zero.mpr ca))

/-- Equal incident work makes the candidate work stress vanish.
The two error budgets must then cover the entire proposed area price. -/
theorem errors (s B e₁ e₂ : ℝ)
    (bulk : s ≤ e₁) (area : B-s ≤ e₂) : B ≤ e₁+e₂ := by linarith

assert_no_sorry bits
assert_no_sorry threeRadii
assert_no_sorry errors

end
end ReciprocalSeam.Cold
