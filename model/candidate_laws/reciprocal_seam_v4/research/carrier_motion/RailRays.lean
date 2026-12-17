import Mathlib.Algebra.Module.LinearMap.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Abel
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite identities for comparing signed field measurements and local light returns. -/
namespace ReciprocalSeamV4.RailRays

/-- A fixed pulse has opposite displacements on the two copies.
    The average distinguishes the preparation while the difference removes it. -/
theorem splitPulse (a c s : ℝ) (hs : s ≠ 0) :
    ((a+s*c)+(a-s*c))/2 = a ∧ ((a+s*c)-(a-s*c))/(2*s) = c := by
  constructor
  · ring
  · field_simp
    ring

/-- Observability of a row rules out every compatible nonzero eigenvector. -/
theorem noProportion {V : Type} [AddCommGroup V] [Module ℝ V]
    (M : V →ₗ[ℝ] V) (w : V →ₗ[ℝ] ℝ) (n : ℕ)
    (observed : ∀ y, (∀ i < n, w ((M : V → V)^[i] y) = 0) → y = 0)
    (x : V) (a : ℝ) (root : M x = a • x) (last : w x = 0) : x = 0 := by
  have iterate (i : ℕ) : (M : V → V)^[i] x = a^i • x := by
    induction i with
    | zero => simp
    | succ i ih =>
      rw [Function.iterate_succ_apply', ih, map_smul, root, smul_smul, pow_succ]
  apply observed
  intro i _
  rw [iterate, map_smul, last, smul_zero]

def dip (c f u : ℝ) := c*f-u

def quad (c h f u v : ℝ) := v-3*c*u+(3*c^2-h)*f

/-- Each row of the transfer from station one to station two, before gains. -/
theorem shiftJet (x y h f u v : ℝ) :
    dip y f u = dip x f u + (y-x)*f ∧
    quad y h f u v = quad x h f u v + 3*(y-x)*dip x f u + 3*y*(y-x)*f := by
  unfold dip quad
  constructor <;> ring

/-- Independent constant gains for three degrees at each receiver. The second
    quadrupole gain and the first two gains at receiver one are the only gains
    needed in addition to the second dipole gain. -/
theorem radiusRatio (x y a b c d : ℝ)
    (hy : y ≠ 0) (hd : y-x ≠ 0) (ha : a ≠ 0) (hb : b ≠ 0)
    (hc : c ≠ 0) (he : d ≠ 0) :
    let t01 := c*(y-x)/a
    let t11 := c/b
    let t12 := d*3*(y-x)/b
    let t02 := d*3*y*(y-x)/a
    t11*t02 ≠ 0 ∧ 1 - t01*t12/(t11*t02) = x/y := by
  dsimp
  constructor
  · exact mul_ne_zero (div_ne_zero hc hb) (div_ne_zero (mul_ne_zero (mul_ne_zero (mul_ne_zero he (by norm_num)) hy) hd) ha)
  · field_simp
    ring

/-- First moments after integration by parts. The local inverse radius is c.
    H has units of inverse local time squared. -/
theorem centroid (m n a b c H : ℝ) (hm : m ≠ 0) (ha : a ≠ 0)
    (hb : b ≠ 0) (hc : c ≠ 0) (hf : 3*c^2-H ≠ 0) :
    a*(c*n+m)/(a*c*m) - n/m = 1/c ∧
    b*((3*c^2-H)*n+3*c*m)/(b*(3*c^2-H)*m) - n/m = 3*c/(3*c^2-H) := by
  constructor <;> field_simp <;> ring

theorem curvature (c H : ℝ) (hc : c ≠ 0) (hf : 3*c^2-H ≠ 0) :
    3*c/(3*c^2-H) ≠ 0 ∧ 3*(1-(1/c)/(3*c/(3*c^2-H))) = H/c^2 := by
  constructor
  · exact div_ne_zero (mul_ne_zero (by norm_num) hc) hf
  · field_simp
    ring

/-- The second moment of the quadrupole can replace the dipole. -/
theorem twoOrders (m n o c A : ℝ)
    (hm : m ≠ 0) (hc : c ≠ 0) (hA : A ≠ 0) :
    let D := 3*c/A
    let e := (A*o+6*c*n+2*m)/(A*m) - o/m - 2*D*(n/m)
    3*e/(2*D) = 1/c := by
  dsimp
  field_simp
  ring

/-- One matched tag at a remote reflector. The observer who reads both
    endpoints removes its own clock origin and the unknown optical distance. -/
theorem midpoint (a b x y d s : ℝ) (hb : b ≠ 0) :
    let mark := a+b*(s-x)
    let early := a+b*(s-y-d)
    let late := a+b*(s-y+d)
    (mark-(early+late)/2)/b = y-x ∧ (late-early)/(2*b) = d := by
  dsimp
  constructor <;> field_simp <;> ring

/-- The cross product of the kernels for the farther and nearer intervals
    is strictly positive after clearing their four positive denominators. -/
theorem radialOrder (z w p q : ℝ) (step : z < w) (farther : p < q) :
    (1-z*q)*(1-w*p) > (1-w*q)*(1-z*p) := by
  nlinarith [mul_pos (sub_pos.mpr step) (sub_pos.mpr farther)]

/-- The optical range determines the spatial inner product in a curved chart. -/
theorem radialGram (h u v c d : ℝ) (hh : h ≠ 0) (range : u*v*c = 1-h*d) :
    (1-u*v*c)/h = d := by
  rw [range]
  field_simp
  ring

/-- In the four-anchor linear system the extra column fixes the lapse. -/
theorem reflector (h d L : ℝ) (hL : L ≠ 0) :
    (1-h*d)/L = 1/L + (-h/L)*d := by
  field_simp
  ring

/-- Once a calibrated decoder recovers the sum of the four pulse blocks,
    three arbitrary early phase displacements cancel on increments. -/
theorem removeThree {V W : Type} [AddCommGroup V]
    (A : V → V → V → V → W) (decode : W → V)
    (cal : ∀ a b c d, decode (A a b c d) = a+b+c+d)
    (x k l m : V) : decode (A (x+k) (l-k) (m-l) (-m)) = x := by
  rw [cal]
  abel

/-- A difference weight annihilating every mask gives an identifiable class. -/
theorem maskedReading {V D : Type} [AddCommGroup V] [Module ℝ V]
    (w : V →ₗ[ℝ] ℝ) (u : D → V) (quiet : ∀ d, w (u d) = 0)
    (x y : V) (d f : D) (different : w x ≠ w y) :
    x + u d ≠ y + u f := by
  intro h
  apply different
  simpa [map_add, quiet] using congrArg (fun z => w z) h

/-- Triangular inversion after expanding a scalar fourth power against
    independent additive noise with the measured reference moments. -/
theorem marginalMoments (a b c d x y z w : ℝ) :
    let p := (a+x)-a
    let q := (b+2*a*x+y)-b-2*a*p
    let r := (c+3*b*x+3*a*y+z)-c-3*b*p-3*a*q
    let s := (d+4*c*x+6*b*y+4*a*z+w)-d-4*c*p-6*b*q-4*a*r
    p = x ∧ q = y ∧ r = z ∧ s = w := by
  dsimp
  refine ⟨?_, ?_, ?_, ?_⟩ <;> ring

assert_no_sorry removeThree
assert_no_sorry maskedReading
assert_no_sorry marginalMoments
assert_no_sorry splitPulse
assert_no_sorry noProportion
assert_no_sorry shiftJet
assert_no_sorry radiusRatio
assert_no_sorry centroid
assert_no_sorry curvature
assert_no_sorry twoOrders
assert_no_sorry midpoint
assert_no_sorry radialOrder
assert_no_sorry radialGram
assert_no_sorry reflector

end ReciprocalSeamV4.RailRays
