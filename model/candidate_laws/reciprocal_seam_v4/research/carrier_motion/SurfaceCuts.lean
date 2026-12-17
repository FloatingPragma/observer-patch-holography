import Mathlib.Algebra.Module.LinearMap.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.SurfaceCuts

/-- Half-shell weights after splitting the two planar channels.
The last equality includes the angular Jacobian. -/
theorem split (q k : ℝ) (h : q ≠ 0) :
    (1/q + q/q^2)/4 = 1/(2*q) ∧
    (1/q - q/q^2)/4 = 0 ∧
    (k*q)/(2*q) = k/2 := by
  constructor
  · field_simp
    ring
  · constructor
    · field_simp
      ring
    · field_simp

/-- Two modular moves with reciprocal factors implement a translation. -/
theorem twoCentres (x b c l : ℝ) (pos : l ≠ 0) :
    (l*(x+c)-c+b)/l-b = x+(1-1/l)*(c-b) := by
  field_simp
  ring

/-- A common gain read as a scalar by the four dilations has zero
spatial derivatives in the basis of centre differences. -/
theorem fourCentres (a m x y z : ℝ)
    (o : m=a) (i : m+x=a) (j : m+y=a) (k : m+z=a) :
    x=0 ∧ y=0 ∧ z=0 := by
  exact ⟨by linarith,by linarith,by linarith⟩

/-- Eight signed corner readings of a single angular channel. -/
def cube (j : ℝ → ℝ) (s a b c : ℝ) : ℝ :=
  j (s+a+b+c) - j (s+a+b) - j (s+a+c) - j (s+b+c) +
    j (s+a) + j (s+b) + j (s+c) - j s

theorem cancel (j : ℝ → ℝ) (s a b c : ℝ)
    (dead : a=0 ∨ b=0 ∨ c=0) : cube j s a b c = 0 := by
  unfold cube
  rcases dead with h | h | h <;> rw [h] <;> simp only [add_zero] <;> ring

theorem isolated (j : ℝ → ℝ) (s d : ℝ) :
    cube j s d d d = j (s+3*d) - 3*j (s+2*d) + 3*j (s+d) - j s := by
  unfold cube
  rw [show s+d+d+d = s+3*d by ring, show s+d+d = s+2*d by ring]
  ring

theorem positive_corners (a : ℝ) (h : 5*a^2=1) :
    (1+a)/(1-a) + (1-a)/(1+a) = 3 := by
  have u : 1-a ≠ 0 := by intro v; rw [show a=1 by linarith] at h; norm_num at h
  have v : 1+a ≠ 0 := by intro w; rw [show a = -1 by linarith] at h; norm_num at h
  field_simp
  nlinarith

theorem threeKnots (a b c : ℝ) :
    let x := -3*c+3*b-a
    let y := 3*c-b
    let z := -c;
    -(x+3*y+6*z) = a ∧ -(y+3*z) = b ∧ -z = c := by
  dsimp
  exact ⟨by ring,by ring,by ring⟩

section Linear
variable {E F : Type*} [AddCommGroup E] [Module ℝ E] [AddCommGroup F] [Module ℝ F]

/-- One normalized inverse cone and its nine tests. Any residual
with the same optical contractions lies on the same line. -/
theorem nullLine (test : E →ₗ[ℝ] F) (unit : E →ₗ[ℝ] ℝ)
    (rank : ∀ z, test z = 0 → unit z = 0 → z = 0)
    (q r : E) (cone : test q = 0) (normal : unit q = -1)
    (balance : test r = 0) : r = (-unit r) • q := by
  apply sub_eq_zero.mp
  apply rank
  · rw [map_sub, map_smul, balance, cone, smul_zero, sub_zero]
  · rw [map_sub, map_smul, normal, smul_eq_mul]
    ring

/-- If the reciprocal pair matrix D is nonsingular and D w = 1,
a nonzero null vector of 11ᵀ − kD/2 forces the curvature k. -/
theorem six (D : E →ₗ[ℝ] E) (total : E →ₗ[ℝ] ℝ)
    (injective : Function.Injective D) (w one z : E) (k : ℝ)
    (invert : D w = one) (nonzero : k ≠ 0) (witness : z ≠ 0)
    (singular : (k/2) • D z = total z • one) : k = 2*total w := by
  have eq : (k/2) • z = (total z) • w := by
    apply injective
    rw [map_smul, map_smul, invert, singular]
  have tn : total z ≠ 0 := by
    intro h
    rw [h,zero_smul] at eq
    have hz : k/2 ≠ 0 := by simp [nonzero]
    have ht := congrArg (fun u : E => (k/2)⁻¹ • u) eq
    dsimp only at ht
    rw [smul_smul, inv_mul_cancel₀ hz, one_smul, smul_zero] at ht
    exact witness ht
  have h := congrArg total eq
  rw [map_smul, map_smul, smul_eq_mul, smul_eq_mul] at h
  apply mul_right_cancel₀ tn
  linarith

end Linear

/-- Area and shape of the calibrated parallel screen distinguish the
trace and the two trace-free components of each optical tide. -/
theorem pencil (t a b c : ℝ) :
    (1-t*a/6)*(1-t*b/6)-(t*c/6)^2 =
    1-t*(a+b)/6 + t^2*(a*b-c^2)/36 := by ring

theorem rings (x g : ℝ) (h : 5*g^2=1) :
    x*(1+g)^2/4 + x*(1-g)^2/4 = 3*x/5 := by
  have := congrArg (fun y : ℝ => x*y) h
  dsimp at this
  linarith

/-- Two free tides and two pencil traces predict the image distortion
at the oblique angle. The first trace is radial. -/
theorem spherical (a b x y c : ℝ) :
    let p := -a*(1-c^2)-b*c^2+x
    let q := -b+x*c^2+y*(1-c^2)
    (q-p)/6 - (p+q-2*(x-b))/6 = (a-b)*(1-c^2)/3 := by
  dsimp
  ring

theorem oblique (a b x y c : ℝ) (angle : 5*c^2=1)
    (radial : 2*(x-b)=0)
    (empty : (-a*(1-c^2)-b*c^2+x)+(-b+x*c^2+y*(1-c^2))=0) :
    ((-b+x*c^2+y*(1-c^2))-(-a*(1-c^2)-b*c^2+x))/6 = 4*(a-b)/15 := by
  have h := spherical a b x y c
  dsimp only at h
  rw [empty, radial, sub_zero, zero_div, sub_zero] at h
  rw [h, show c^2=1/5 by linarith]
  ring

/-- A scalar gain affine along co-directed rays cannot have this
opposite-ray response, even on a three-point stencil. -/
theorem gainOnly (t d k : ℝ) (time : 0 < t) (gap : 0 < d)
    (mid : 2*k*(t+d)^3 - 2*(2*k*t^3) + 2*k*(t-d)^3 = 0) : k = 0 := by
  have h : k*(12*t*d^2) = 0 := by
    rw [← mid]
    ring
  have nz : 12*t*d^2 ≠ 0 :=
    ne_of_gt (mul_pos (mul_pos (by norm_num) time) (pow_pos gap 2))
  exact (mul_eq_zero.mp h).resolve_right nz

/-- Longitudinal derivative of the curvature carried by the two
scale factors. All rows have been multiplied by t^2. -/
theorem transverse (t vttx vxxx vxT ux uxT uttx uxxx : ℝ) :
    let qx := vxxx - vttx - uxxx + uttx
    let xx := -2*t^2*vxxx+t^2*(uttx-uxxx)-2*t*(uxT+vxT)-6*ux
    let yy := t^2*(vttx-vxxx)-4*t*vxT-6*ux
    let txT := -2*t^2*vttx-2*t*uxT+2*ux
    let tx := -2*t*vxT-2*ux
    t^2*qx = xx-3*yy-txT+5*tx := by
  dsimp
  ring

theorem shapeDifference (k t a b : ℝ)
    (slope : b-a = (-k*t^4/2)*(1/16)) :
    b-a = -(1/4)*(k*t^4/8) := by
  rw [slope]
  ring

assert_no_sorry gainOnly
assert_no_sorry transverse
assert_no_sorry shapeDifference
assert_no_sorry split
assert_no_sorry twoCentres
assert_no_sorry fourCentres
assert_no_sorry cancel
assert_no_sorry isolated
assert_no_sorry positive_corners
assert_no_sorry threeKnots
assert_no_sorry nullLine
assert_no_sorry six
assert_no_sorry pencil
assert_no_sorry rings
assert_no_sorry spherical
assert_no_sorry oblique
end ReciprocalSeamV4.SurfaceCuts
