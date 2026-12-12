import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Tangential sector of a uniform Maxwell layer. T is one light step,
L is the normal thickness and g is the SQUARED charge unit. -/
namespace Grain

theorem same_strength {L T g s : ℝ} (positive : 0 < s) :
    T * (s*g) / (s*L) = T * g / L := by
  rw [show T * (s*g) = s * (T*g) by ring, mul_div_mul_left _ _ positive.ne']

/-- The planar response map must have no other dependence on the
normal thickness or charge conversion. -/
theorem same_record {X : Type*} (response : ℝ → X)
    {L T g s : ℝ} (positive : 0 < s) :
    response (T * (s*g) / (s*L)) = response (T * g / L) := by
  rw [same_strength positive]

/-- Once T is fixed, this is the only freedom in this pair of parameters. -/
theorem only_scale {T g g' L L' : ℝ} (t : 0 < T) (l : 0 < L) (r : 0 < L')
    (equal : T*g/L = T*g'/L') :
    ∃ s : ℝ, 0 < s ∧ L' = s*L ∧ g' = s*g := by
  refine ⟨L'/L, div_pos r l, (div_mul_cancel₀ L' l.ne').symm, ?_⟩
  rw [div_mul_eq_mul_div, eq_div_iff l.ne']
  apply mul_left_cancel₀ t.ne'
  have h := (div_eq_div_iff l.ne' r.ne').mp equal
  nlinarith only [h]

/-- A resolved normal travel time distinguishes the two representatives. -/
theorem echo {T g L u r : ℝ} (t : 0 < T)
    (action : u*L = T*g) (clock : r*T = 2*L) :
    u*r = 2*g := by
  apply mul_right_cancel₀ t.ne'
  rw [mul_assoc, clock]
  nlinarith only [action]

/-- Here p is √π and φ the golden ratio. Both physical identifications
are explicit inputs. -/
theorem grain {u r g p α P φ : ℝ} (pn : p ≠ 0) (probe : u*r = 2*g)
    (charge : 9*g = 4*p^2*α) (mapping : P = φ+p*α) :
    P = φ + 9*u*r/(8*p) := by
  rw [mapping]
  apply congrArg (φ + ·)
  apply (eq_div_iff (show (8:ℝ)*p ≠ 0 by exact mul_ne_zero (by norm_num) pn)).mpr
  nlinarith only [probe, charge]

/-- Independent ordinary coupling route. The mass length and the
inertial energy have independent calibrations. -/
theorem ordinary {A T H G P energy mass : ℝ} (t : T ≠ 0) (m : mass ≠ 0)
    (light : A = H*T^2) (pixel : A = P*G) (ordinary : mass = G*energy) :
    P = H * (energy*T) / (mass/T) := by
  rw [eq_div_iff (div_ne_zero m t), ← mul_div_assoc, div_eq_iff t, ordinary]
  have change : P*G = H*T^2 := pixel.symm.trans light
  rw [← mul_assoc, change]
  ring

assert_no_sorry ordinary
assert_no_sorry same_strength
assert_no_sorry same_record
assert_no_sorry only_scale
assert_no_sorry echo
assert_no_sorry grain
end Grain
