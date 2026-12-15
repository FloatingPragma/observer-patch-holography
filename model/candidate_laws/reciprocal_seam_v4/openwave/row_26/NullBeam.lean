import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! One scalar preparation on a supplied null coordinate. The chart,
nullness, common calibration and interpretation of the mixed derivative
as a physical stress are separate premises. -/

namespace ReciprocalSeam.NullBeam

noncomputable def K (l r : ℝ) : ℝ :=
  l*r + (1-l^2)*(1-r^2)/4 - (1+l^2)*(1+r^2)/4

/-- Two profiles share the first arm equally with amplitude g.
A single unit-amplitude profile supplies the second arm. -/
theorem mixture (l r g : ℝ) (gain : g^2 = 2) :
    ((g*l)*(g*r) + (g*((1-l^2)/2))*(g*((1-r^2)/2)))/2 -
      ((1+l^2)/2)*((1+r^2)/2) = K l r := by
  unfold K
  calc
    _ = g^2/2 * (l*r + (1-l^2)*(1-r^2)/4) - (1+l^2)*(1+r^2)/4 := by ring
    _ = _ := by rw [gain]; ring

theorem covariance (l r : ℝ) : K l r = -(l-r)^2/2 := by
  unfold K
  ring

theorem diagonal (l : ℝ) : K l l = 0 := by
  rw [covariance]
  ring

theorem first (l r : ℝ) : deriv (fun z => K l z) r = l-r := by
  have h : HasDerivAt (fun z : ℝ => l-z) (-1) r := (hasDerivAt_id' r).const_sub l
  simp only [covariance]
  have d := ((h.fun_pow 2).neg.div_const 2).deriv
  exact d.trans (by norm_num)

theorem mixed (l r : ℝ) :
    deriv (fun x => deriv (fun z => K x z) r) l = 1 := by
  simp only [first]
  exact ((hasDerivAt_id' l).sub_const r).deriv

/-- Any two nonzero sampling steps, including signed steps. -/
theorem rectangle (l r h k : ℝ) (hh : h ≠ 0) (hk : k ≠ 0) :
    (K (l+h) (r+k) - K (l+h) r - K l (r+k) + K l r)/(h*k) = 1 := by
  rw [div_eq_iff (mul_ne_zero hh hk)]
  simp only [covariance]
  ring

/-- Subtract the centered stencil bias before the two taps. -/
theorem cubic (l h : ℝ) (hh : h ≠ 0) :
    (((l+h)^3/3-h^2*(l+h)/3) - ((l-h)^3/3-h^2*(l-h)/3))/(2*h) = l^2 := by
  field_simp
  ring

/-- Symmetric three-by-three determinant, diagonal first, then 12, 13, 23. -/
noncomputable def det3 (a b c d e f : ℝ) : ℝ :=
  a*b*c + 2*d*e*f - a*f^2 - b*e^2 - c*d^2

theorem determinant (x y z : ℝ) :
    det3 (K x x) (K y y) (K z z) (K x y) (K x z) (K y z) =
      -((x-y)*(x-z)*(y-z))^2/4 := by
  unfold det3
  simp only [diagonal, covariance]
  ring

/-- Even arbitrary signed weights on two real profiles cannot reproduce the
six comparisons at three distinct coordinate values. -/
theorem no_two {x y z : ℝ} (xy : x ≠ y) (xz : x ≠ z) (yz : y ≠ z)
    (p q : ℝ) (u v : ℝ → ℝ)
    (xx : K x x = p*u x*u x + q*v x*v x)
    (yy : K y y = p*u y*u y + q*v y*v y)
    (zz : K z z = p*u z*u z + q*v z*v z)
    (a : K x y = p*u x*u y + q*v x*v y)
    (b : K x z = p*u x*u z + q*v x*v z)
    (c : K y z = p*u y*u z + q*v y*v z) : False := by
  have h : det3 (K x x) (K y y) (K z z) (K x y) (K x z) (K y z) = 0 := by
    rw [xx, yy, zz, a, b, c]
    unfold det3
    ring
  rw [determinant] at h
  have nz := mul_ne_zero (mul_ne_zero (sub_ne_zero.mpr xy) (sub_ne_zero.mpr xz))
    (sub_ne_zero.mpr yz)
  exact div_ne_zero (neg_ne_zero.mpr (pow_ne_zero 2 nz)) (by norm_num) h

/-- A common nonzero gain cancels from the pointwise ratio. Here p = π²,
R is the ball radius and ℓ fixes the coordinate difference of the tips. -/
theorem vacuum_ratio {g p R ℓ l r C δC : ℝ} (hg : 0 < g) (hp : 0 < p)
    (hR : 0 < R) (tips : l-r = 2*R*ℓ)
    (vacuum : C = -g/(16*p*R^2)) (change : δC = g*K l r) :
    δC/C = 60*(8*p*R^4*ℓ^2/15) := by
  rw [vacuum, change, covariance, tips]
  field_simp
  ring

/-- Fixed-volume balance on this same ball is an independent premise. -/
theorem area_ratio {g p R ℓ l r C δC η δA : ℝ} (hg : 0 < g) (hp : 0 < p)
    (hR : 0 < R) (tips : l-r = 2*R*ℓ)
    (vacuum : C = -g/(16*p*R^2)) (change : δC = g*K l r)
    (balance : η*δA + 8*p*R^4*ℓ^2/15 = 0) :
    δC/C = -60*η*δA := by
  rw [vacuum_ratio hg hp hR tips vacuum change, eq_neg_of_add_eq_zero_right balance]
  ring

/-- At finite drive p is the vacuum probability of no click. The two
attenuation factors u and v are those at the single-profile strength.
The equally mixed first arm doubles that strength in both profiles. -/
theorem no_click {p a b u v : ℝ} (hp : 0 < p)
    (armA : a = p*(u^2 + v^2)/2) (armB : b = p*v) :
    2*a/p - (b/p)^2 = u^2 := by
  rw [armA, armB]
  field_simp
  ring

noncomputable def meter (p a b : ℝ) : ℝ :=
  -Real.log (2*a/p - (b/p)^2)/p

/-- The calibrated exponential response is a detector hypothesis. The
nuisance attenuation v need not be known. -/
theorem no_click_power {p a b z v : ℝ} (hp : 0 < p)
    (armA : a = p*((Real.exp (-p*z))^2 + v^2)/2) (armB : b = p*v) :
    meter p a b = 2*z := by
  unfold meter
  rw [no_click hp armA armB, Real.log_pow, Real.log_exp, div_eq_iff hp.ne']
  norm_num
  ring

/-- At common scale g, the two boosted modes may have different references
and different nuisance powers. X and Y denote their target powers. -/
theorem boost_ratio {p a b v q c d w g X Y : ℝ} (hp : 0 < p) (hq : 0 < q)
    (hg : 0 < g) (hy : 0 < Y)
    (armA : a = p*((Real.exp (-p*(g*X)))^2 + v^2)/2) (armB : b = p*v)
    (armC : c = q*((Real.exp (-q*(g*Y)))^2 + w^2)/2) (armD : d = q*w) :
    0 < meter q c d ∧ meter p a b / meter q c d = X/Y := by
  rw [no_click_power hp armA armB, no_click_power hq armC armD]
  have h2 : 0 < (2 : ℝ) := by norm_num
  constructor
  · exact mul_pos h2 (mul_pos hg hy)
  · rw [mul_div_mul_left _ _ h2.ne', mul_div_mul_left _ _ hg.ne']

assert_no_sorry mixture
assert_no_sorry covariance
assert_no_sorry diagonal
assert_no_sorry first
assert_no_sorry mixed
assert_no_sorry rectangle
assert_no_sorry cubic
assert_no_sorry determinant
assert_no_sorry no_two
assert_no_sorry vacuum_ratio
assert_no_sorry area_ratio
assert_no_sorry no_click
assert_no_sorry no_click_power
assert_no_sorry boost_ratio

end ReciprocalSeam.NullBeam
