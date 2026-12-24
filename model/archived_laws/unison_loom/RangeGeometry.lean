import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Finite arithmetic of the four-station test in RANGE_GEOMETRY.md.
The hypotheses include a static optical survey, independent bearings and,
for separation, an independent relative calibration of the clocks.
No inference here identifies a packet path with a light ray.
-/

namespace Loom.RangeGeometry
noncomputable section

theorem half_trip (offset gain start d : ℝ) :
    ((offset + gain * (start + 2*d)) - (offset + gain*start))/2 = gain*d := by
  ring

theorem remove_dwell (r delay : ℝ) : 2*(r + delay) - (r + 2*delay) = r := by
  ring

theorem common_unit (g₀ g d e : ℝ) (hg : 0 < g) (hd : 0 < d) :
    (g₀*d)*(g*e)/(g*d) = g₀*e := by
  have hn := hg.ne'
  have hm := hd.ne'
  field_simp

-- Unknown station gains absorb any alternative positive lapse at each site.
theorem alias_gain (f n m : ℝ) (hf : 0 < f) (hn : 0 < n) (hm : 0 < m) :
    ∃ g : ℝ, 0 < g ∧ ∀ d : ℝ, g*m*d = f*n*d := by
  refine ⟨f*n/m, div_pos (mul_pos hf hn) hm, fun d => ?_⟩
  rw [div_mul_cancel₀ _ hm.ne']

-- Two directions in a plane cannot see the component normal to the plane.
theorem complete_normal (u v : ℝ) (h : u^2 + v^2 < 1) :
    ∃ w : ℝ, u^2 + v^2 + w^2 = 1 := by
  refine ⟨Real.sqrt (1 - (u^2 + v^2)), ?_⟩
  rw [Real.sq_sqrt (sub_nonneg.mpr h.le)]
  ring

-- The last hypothesis is nonnegativity of the squared norm of the sum
-- of three unit bearings, whose pairwise cosines are a,b,c.
theorem star_obstruction {a b c : ℝ}
    (h₁ : 3/4 < (1-a)/2) (h₂ : 3/4 < (1-b)/2) (h₃ : 3/4 < (1-c)/2)
    (h : 0 ≤ 3 + 2*(a+b+c)) : False := by
  linarith

-- G has unit diagonal and off-diagonal entries a,b,c in order 12,13,23.
def detG (a b c : ℝ) : ℝ := 1 + 2*a*b*c - a^2 - b^2 - c^2

def numerator (a b c x y z : ℝ) : ℝ :=
  (1-c^2)*x^2 + (1-b^2)*y^2 + (1-a^2)*z^2 +
    2*((b*c-a)*x*y + (a*c-b)*x*z + (a*b-c)*y*z)

-- u,v,w are components in the measured direction basis. x,y,z are
-- dot products against these directions, so [x y z]ᵀ = G [u v w]ᵀ.
theorem gram_identity {a b c x y z u v w : ℝ}
    (hx : x = u + a*v + b*w) (hy : y = a*u + v + c*w) (hz : z = b*u + c*v + w) :
    numerator a b c x y z = detG a b c * (u*x + v*y + w*z) := by
  rw [hx, hy, hz]
  unfold numerator detG
  ring

theorem strict_gap {a b c x y z u v w : ℝ}
    (hx : x = u + a*v + b*w) (hy : y = a*u + v + c*w) (hz : z = b*u + c*v + w)
    (hg : 0 < detG a b c) :
    numerator a b c x y z < detG a b c ↔ u*x + v*y + w*z < 1 := by
  rw [gram_identity hx hy hz]
  exact Iff.trans (by rw [mul_one]) (mul_lt_mul_iff_right₀ hg)

private theorem cross {a δ : ℝ} (ha : |a| ≤ δ) (u v : ℝ) :
    0 ≤ δ*(u^2 + v^2) + 2*a*u*v := by
  obtain ⟨h, k⟩ := abs_le.mp ha
  have hp : 0 ≤ δ + a := by linarith
  have hm : 0 ≤ δ - a := by linarith
  linarith only [mul_nonneg hp (sq_nonneg (u+v)), mul_nonneg hm (sq_nonneg (u-v))]

-- A conservative interval test. All three absolute off-diagonal cosines
-- are bounded above by δ. Any unit Rindler gradient must project this much.
theorem flat_floor {a b c x y z u v w δ : ℝ}
    (ha : |a| ≤ δ) (hb : |b| ≤ δ) (hc : |c| ≤ δ) (hδ : 0 ≤ 1 - 2*δ)
    (hx : x = u + a*v + b*w) (hy : y = a*u + v + c*w) (hz : z = b*u + c*v + w)
    (unit : u*x + v*y + w*z = 1) :
    1 - 2*δ ≤ x^2 + y^2 + z^2 := by
  have h : (1 - 2*δ)*(u^2+v^2+w^2) ≤ 1 := by
    rw [hx, hy, hz] at unit
    linarith only [unit, cross ha u v, cross hb u w, cross hc v w]
  have eq := congrArg (fun r => (1 - 2*δ)*r) unit
  dsimp only at eq
  linarith only [eq, mul_le_mul_of_nonneg_left h hδ,
    sq_nonneg (x-(1-2*δ)*u), sq_nonneg (y-(1-2*δ)*v), sq_nonneg (z-(1-2*δ)*w)]

assert_no_sorry half_trip
assert_no_sorry remove_dwell
assert_no_sorry common_unit
assert_no_sorry alias_gain
assert_no_sorry complete_normal
assert_no_sorry star_obstruction
assert_no_sorry gram_identity
assert_no_sorry strict_gap
assert_no_sorry flat_floor

end
end Loom.RangeGeometry
