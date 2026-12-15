import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite identities behind a survey of a centre and four tips.
The common spatial metric, geodesic expansion and remainder estimates
are independent hypotheses. The sign convention is positive on a sphere. -/

namespace ReciprocalSeam.TetraRanges

/-- Matrix of the curvature operator on oriented planes in a 3D frame. -/
structure Curv where
  a : ℝ
  b : ℝ
  c : ℝ
  d : ℝ
  e : ℝ
  f : ℝ

noncomputable def scalar (k : Curv) : ℝ := 2 * (k.a + k.b + k.c)

abbrev Vec := ℝ × ℝ × ℝ

/-- The directions are u/√3 and v/√3. Their wedge has components
(u × v)/3 in the oriented plane basis. -/
noncomputable def sectionTerm (k : Curv) (u v : Vec) : ℝ :=
  let x := (u.2.1 * v.2.2 - u.2.2 * v.2.1) / 3
  let y := (u.2.2 * v.1 - u.1 * v.2.2) / 3
  let z := (u.1 * v.2.1 - u.2.1 * v.1) / 3
  k.a*x^2 + k.b*y^2 + k.c*z^2 + 2*(k.d*x*y + k.e*y*z + k.f*z*x)

noncomputable def edges (f : Vec → Vec → ℝ) : ℝ :=
  let u : Vec := (1,1,1)
  let v : Vec := (1,-1,-1)
  let w : Vec := (-1,1,-1)
  let z : Vec := (-1,-1,1)
  f u v + f u w + f u z + f v w + f v z + f w z

theorem six_planes (k : Curv) :
    edges (sectionTerm k) = 8 * scalar k / 9 := by
  unfold edges sectionTerm scalar
  dsimp
  ring

/-- Four equal squared radii and six supplied squared distances through
order four. All ten remainder contributions are collected in e. -/
theorem regular (k : Curv) (r e L : ℝ)
    (ranges : L = 4*(4*r^2) -
      edges (fun u v => 8*r^2/3 - r^4 * sectionTerm k u v / 3) + e) :
    L = 8*r^4 * scalar k / 27 + e := by
  rw [ranges, ← show edges (sectionTerm k) * 9 / 8 = scalar k from by
    rw [six_planes]; ring]
  unfold edges
  dsimp
  ring

/-- Radii a,b,c,t and edge readings p,q,r,x,y,z are all squared.
This is one-transpose times the observed four-tip Gram matrix times one. -/
theorem gram_sum (a b c t p q r x y z : ℝ) :
    a+b+c+t + 2*((a+b-p)/2 + (a+c-q)/2 + (b+c-r)/2 +
      (a+t-x)/2 + (b+t-y)/2 + (c+t-z)/2) =
    4*(a+b+c+t) - (p+q+r+x+y+z) := by
  ring

/- For the zero-sum elimination of tetra_ranges.py, work in the basis
of rows of T followed by the all-ones vector. For the measured Gram G,
the block A below is T G Tᵀ, (x,y,z) is T G 1 and t = 1ᵀ G 1.
The fourth vector has length 2. The determinant in det_read is the
transformed determinant, equal to four times det G for orthonormal T.
A different application to the original tip basis is schur_shift. -/

/-- Symmetric Gram block [a d e, d b f, e f c]. -/
noncomputable def det3 (a b c d e f : ℝ) : ℝ :=
  a*b*c + 2*d*e*f - a*f^2 - b*e^2 - c*d^2

/-- Determinant of the anchor block bordered by (x,y,z) and diagonal t,
expanded by permutations. -/
noncomputable def det4 (a b c d e f x y z t : ℝ) : ℝ :=
  a*b*c*t - a*b*z^2 - a*c*y^2 - b*c*x^2 - a*t*f^2 - b*t*e^2 - c*t*d^2 +
  d^2*z^2 + e^2*y^2 + f^2*x^2 + 2*(a*f*y*z + b*e*x*z + c*d*x*y + t*d*e*f)
  - 2*(d*f*x*z + d*e*y*z + e*f*x*y)

noncomputable def adj (a b c d e f x y z : ℝ) : ℝ :=
  (b*c-f^2)*x^2 + (a*c-e^2)*y^2 + (a*b-d^2)*z^2 +
    2*((e*f-c*d)*x*y + (d*f-b*e)*x*z + (d*e-a*f)*y*z)

theorem det_read (a b c d e f x y z t : ℝ) (ha : det3 a b c d e f ≠ 0) :
    det4 a b c d e f x y z t / det3 a b c d e f =
      t - adj a b c d e f x y z / det3 a b c d e f := by
  field_simp
  unfold det4 det3 adj
  ring

/-- Residual wᵀ G w for w = 1 − Tᵀ (i,j,k) and A (i,j,k) = (x,y,z). -/
theorem zero_sum_fit (a b c d e f x y z t i j k : ℝ)
    (ha : det3 a b c d e f ≠ 0)
    (hx : x = a*i+d*j+e*k) (hy : y = d*i+b*j+f*k) (hz : z = e*i+f*j+c*k) :
    t + a*i^2 + b*j^2 + c*k^2 + 2*(d*i*j+e*i*k+f*j*k-x*i-y*j-z*k)
      = det4 a b c d e f x y z t / det3 a b c d e f := by
  rw [hx, hy, hz]
  field_simp
  unfold det4 det3
  ring

/-- Arbitrary linear combination of the first three directions with the fourth.
Choosing (i,j,k) to cancel the Euclidean displacement removes that term
even when the actual directions differ from the ideal tetrahedron. -/
theorem arbitrary_shift (a b c d e f x y z t i j k : ℝ)
    (ha : det3 a b c d e f ≠ 0) :
    det4 a b c d e f x y z t / det3 a b c d e f =
      t + a*i^2 + b*j^2 + c*k^2 + 2*(d*i*j+e*i*k+f*j*k+x*i+y*j+z*k)
      - adj a b c d e f (x+a*i+d*j+e*k) (y+d*i+b*j+f*k) (z+e*i+f*j+c*k)
      / det3 a b c d e f := by
  field_simp
  unfold det4 det3 adj
  ring

/-- L is the sum of all entries of the four-tip Gram matrix.
The determinant ratio subtracts the residual of its first three row sums,
weighted by the inverse anchor matrix. -/
theorem schur_shift (a b c d e f x y z t L : ℝ)
    (ha : det3 a b c d e f ≠ 0)
    (hl : L = a+b+c+t+2*(d+e+f+x+y+z)) :
    det4 a b c d e f x y z t / det3 a b c d e f =
      L - adj a b c d e f (x+a+d+e) (y+d+b+f) (z+e+f+c) / det3 a b c d e f := by
  rw [hl]
  field_simp
  unfold det4 det3 adj
  ring

assert_no_sorry zero_sum_fit
assert_no_sorry gram_sum
assert_no_sorry arbitrary_shift
assert_no_sorry six_planes
assert_no_sorry regular
assert_no_sorry det_read
assert_no_sorry schur_shift
#print axioms regular
#print axioms schur_shift

end ReciprocalSeam.TetraRanges
