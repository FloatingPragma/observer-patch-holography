import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! Scalar clock reconstruction and the spatial rank test for the seven receivers.
The hypotheses concern directed front durations and measured scalar products.
An interpretation of the travel paths as geodesics is a separate premise. -/

namespace ReciprocalSeamV4.ReturnClocks
open Matrix

noncomputable section

/-- Given front times o-i, i-o, o-j, j-o, i-j, j-i, the reader only
uses totals on closed paths from o. -/
theorem midpoint (a b c d e f : ℝ) :
    let i := (a+b)/2
    let j := (c+d)/2
    let ij := (a+e+d)-i-j
    let ji := (c+f+b)-i-j
    ij = e + (a-b)/2 - (c-d)/2 ∧
    (ij+ji)/2 = (e+f)/2 ∧ ij-ji = (a+e+d)-(c+f+b) := by
  dsimp
  exact ⟨by ring, by ring, by ring⟩

/-- Station-dependent launch and detection costs and clock offsets
cannot change the time difference around a triangle. -/
theorem triangle (a b c x y z i j k : ℝ) :
    (a+i+y)+(b+j+z)+(c+k+x) = (a+k+z)+(c+j+y)+(b+i+x) := by ring

theorem velocity (x t d v w : ℝ) (h : v*t=x) (k : w*(t+d)=x) :
    w*(t+d)=v*t := k.trans h.symm

/-- Reverse triangle inequality after separating the third bin. The
product bounds the probability of the named two-leg return at any age. -/
theorem noZero (p a b rest response f u v : ℝ)
    (hp : f ≤ p) (ha : a ≤ u) (hb : b ≤ v)
    (hu : 0 ≤ u) (h0 : 0 ≤ b)
    (other : rest ≤ a*b-p) (triangleBound : p-rest ≤ response)
    (contrast : 0 < 2*f-u*v) :
    0 < response := by
  have product := mul_le_mul ha hb h0 hu
  linarith

theorem frontForcesLegs (a b c d : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hc : 0 ≤ c) (hd : 0 ≤ d) (h : a+b+c+d=0) :
    a=0 ∧ b=0 ∧ c=0 ∧ d=0 := by
  constructor
  · linarith
  constructor
  · linarith
  constructor <;> linarith

/-- A closed transit across d links, with two end waits. -/
theorem returnCount (s t u v a b p d : ℝ)
    (start : s+t=p) (finish : u+v=p) (inside : a+b=(d-1)*p) :
    (s+a+v)+(u+b+t)=(d+1)*p := by linarith

private theorem outerGram (a b c d : ℝ) :
    Matrix.det (!![a,b,b; b,c,d; b,d,c] : Matrix (Fin 3) (Fin 3) ℝ) =
      a*c*c - a*d*d - b*b*c + b*d*b + b*b*d - b*c*b := by
  rw [Matrix.det_fin_three]
  rfl

/-- The three-vector determinant of the range Gram and the extra
squared radius when the centre is included. -/
theorem outerFour :
    let r : ℝ := 3/2
    let l : ℝ := 5/2
    let m := r^2/2
    Matrix.det (!![r^2,m,m; m,l^2,l^2-m; m,l^2-m,l^2] :
      Matrix (Fin 3) (Fin 3) ℝ) = 3321/128 ∧
    r^2-(l^2/4+r^2/8) = 13/32 := by
  dsimp only
  rw [outerGram]
  norm_num

abbrev V := Fin 3 → ℝ
def dot (x y : V) : ℝ := x 0*y 0 + x 1*y 1 + x 2*y 2

theorem comm (x y : V) : dot x y = dot y x := by unfold dot; ring

def paired (x y : Fin 4 → V) : Matrix (Fin 4) (Fin 4) ℝ :=
  Matrix.of fun i j => dot (x i) (y j)

theorem fourInThree (x y : Fin 4 → V) : (paired x y).det = 0 := by
  let A : Matrix (Fin 4) (Fin 4) ℝ :=
    Matrix.of fun i => ![x i 0,x i 1,x i 2,0]
  let B : Matrix (Fin 4) (Fin 4) ℝ :=
    Matrix.of fun j => ![y j 0,y j 1,y j 2,0]
  have h : paired x y = A * Bᵀ := by
    ext i j
    simp [paired, dot, A, B, Matrix.mul_apply, Fin.sum_univ_succ, add_assoc]
  rw [h, Matrix.det_mul,
    Matrix.det_eq_zero_of_column_eq_zero (A := A) 3 (by intro i; simp [A]), zero_mul]

private theorem firstRow (M : Matrix (Fin 4) (Fin 4) ℝ)
    (h1 : M 0 1 = 0) (h2 : M 0 2 = 0) (h3 : M 0 3 = 0) :
    M.det = M 0 0 *
      (M 1 1 * M 2 2 * M 3 3 - M 1 1 * M 2 3 * M 3 2 -
       M 1 2 * M 2 1 * M 3 3 + M 1 2 * M 2 3 * M 3 1 +
       M 1 3 * M 2 1 * M 3 2 - M 1 3 * M 2 2 * M 3 1) := by
  rw [Matrix.det_succ_row_zero, Fin.sum_univ_succ, Fin.sum_univ_succ,
    Fin.sum_univ_succ, Fin.sum_univ_one]
  change _ + ((-1:ℝ)^1*M 0 1*_ + ((-1:ℝ)^2*M 0 2*_ + (-1:ℝ)^3*M 0 3*_)) = _
  rw [h1,h2,h3]
  simp only [mul_zero, zero_mul, add_zero, Fin.val_zero, pow_zero, one_mul]
  rw [Matrix.det_fin_three]
  rfl

/-- Two nonzero orthogonal contrasts, one from each side. The cross
minor has to vanish in three spatial dimensions. -/
theorem twoContrasts (a b c d u v : V)
    (hu : dot u u ≠ 0) (hv : dot v v ≠ 0)
    (huc : dot u c=0) (hud : dot u d=0) (huv : dot u v=0)
    (hav : dot a v=0) (hbv : dot b v=0) :
    dot a c * dot b d - dot a d * dot b c = 0 := by
  let x := ![u,a,b,v]
  let y := ![u,c,d,v]
  have h := fourInThree x y
  rw [firstRow _ huc hud huv] at h
  change dot u u *
    (dot a c*dot b d*dot v v - dot a c*dot b v*dot v d -
      dot a d*dot b c*dot v v + dot a d*dot b v*dot v c +
      dot a v*dot b c*dot v d - dot a v*dot b d*dot v c) = 0 at h
  rw [hav,hbv] at h
  apply (mul_eq_zero.mp (show (dot a c * dot b d - dot a d * dot b c)*dot v v = 0 by
    have h' := (mul_eq_zero.mp h).resolve_left hu
    linarith)).resolve_right hv

/-- Each side must have two independent projected vectors if its
three locations are not collinear with the centre. Two mutually
perpendicular planes are impossible in dimension three. -/
theorem equalSide (a b c d : V) (ab : dot a a*dot b b - dot a b*dot b a ≠ 0)
    (cd : dot c c*dot d d - dot c d*dot d c ≠ 0) (cc : dot c c ≠ 0)
    (ac : dot a c = 0) (ad : dot a d = 0)
    (bc : dot b c = 0) (bd : dot b d = 0) : False := by
  let v : V := fun i => dot c c * d i - dot d c * c i
  have vc : dot v c = 0 := by simp only [v, dot]; ring
  have av : dot a v = 0 := by
    calc
      _ = dot c c * dot a d - dot d c * dot a c := by simp only [v, dot]; ring
      _ = 0 := by rw [ac,ad]; ring
  have bv : dot b v = 0 := by
    calc
      _ = dot c c * dot b d - dot d c * dot b c := by simp only [v, dot]; ring
      _ = 0 := by rw [bc,bd]; ring
  have vv : dot v v ≠ 0 := by
    have eq : dot v v = dot c c * (dot c c*dot d d - dot c d*dot d c) := by
      simp only [v, dot]; ring
    rw [eq]
    exact mul_ne_zero cc cd
  apply ab
  exact twoContrasts a b a b c v cc vv ((comm c a).trans ac)
    ((comm c b).trans bc) ((comm c v).trans vc) av bv

def combine (x : Fin 3 → V) (a b c : ℝ) : V :=
  fun i => a * x 0 i + b * x 1 i + c * x 2 i

theorem mix (x : Fin 3 → V) (v : V) (a b c : ℝ) :
    dot (combine x a b c) v = a*dot (x 0) v + b*dot (x 1) v + c*dot (x 2) v := by
  simp only [dot, combine]; ring

/-- The null combination of two columns of angular responses. -/
def normal (x : Fin 3 → V) (p q : Fin 3 → ℝ) : V :=
  combine x (p 1*q 2-p 2*q 1) (p 2*q 0-p 0*q 2) (p 0*q 1-p 1*q 0)

theorem normalKills (x : Fin 3 → V) (p q : Fin 3 → ℝ) (v : V) (s t : ℝ)
    (row : ∀ i, dot (x i) v = p i*s + q i*t) :
    dot (normal x p q) v = 0 := by
  rw [normal, mix, row, row, row]; ring

/-- If the central products have two features on each side and
the corresponding normals survive, every two by two minor vanishes. -/
theorem normalMinor (x y : Fin 3 → V) (p q r s : Fin 3 → ℝ)
    (nx : dot (normal x p q) (normal x p q) ≠ 0)
    (ny : dot (normal y r s) (normal y r s) ≠ 0)
    (left : ∀ j, ∃ a b, ∀ i, dot (x i) (y j) = p i*a + q i*b)
    (right : ∀ i, ∃ a b, ∀ j, dot (y j) (x i) = r j*a + s j*b)
    (i k j l : Fin 3) :
    dot (x i) (y j)*dot (x k) (y l) - dot (x i) (y l)*dot (x k) (y j) = 0 := by
  have hx (b : Fin 3) : dot (normal x p q) (y b) = 0 := by
    obtain ⟨m,n,h⟩ := left b
    exact normalKills _ _ _ _ m n h
  have hy (a : Fin 3) : dot (x a) (normal y r s) = 0 := by
    obtain ⟨m,n,h⟩ := right a
    rw [comm]
    exact normalKills _ _ _ _ m n h
  have hxy : dot (normal x p q) (normal y r s) = 0 := by
    rw [normal, mix, hy, hy, hy]; ring
  exact twoContrasts _ _ _ _ _ _ nx ny (hx j) (hx l) hxy (hy i) (hy k)

def flat (u v c : ℝ) := ((u+c)^2+(v+c)^2-(u+v)^2)/2

theorem flatMinor (u w v z c : ℝ) :
    flat u v c * flat w z c - flat u z c * flat w v c =
      -2*c^2*(w-u)*(z-v) := by
  unfold flat
  ring

def hyp (u v c : ℝ) := Real.cosh (u+c)*Real.cosh (v+c)-Real.cosh (u+v)

private theorem bilinear (p q a b x y d e z w : ℝ) :
    let f := fun r s t l : ℝ => (p*r+q*s)*(p*t+q*l) - (r*t+s*l)
    f a b d e * f x y z w - f a b z w * f x y d e =
      (1-p^2-q^2)*(a*y-b*x)*(d*w-e*z) := by
  dsimp
  ring

theorem hypMinor (u w v z c : ℝ) :
    hyp u v c * hyp w z c - hyp u z c * hyp w v c =
      -2*Real.sinh c^2*Real.sinh (w-u)*Real.sinh (z-v) := by
  have h : 1-Real.cosh c^2-Real.sinh c^2 = -2*Real.sinh c^2 := by
    linarith [Real.cosh_sq_sub_sinh_sq c]
  unfold hyp
  simp only [Real.cosh_add, Real.sinh_sub]
  have hh := bilinear (Real.cosh c) (Real.sinh c) (Real.cosh u) (Real.sinh u)
    (Real.cosh w) (Real.sinh w) (Real.cosh v) (Real.sinh v) (Real.cosh z) (Real.sinh z)
  dsimp only at hh
  rw [h] at hh
  convert hh using 1 <;> ring

assert_no_sorry midpoint
assert_no_sorry triangle
assert_no_sorry velocity
assert_no_sorry noZero
assert_no_sorry frontForcesLegs
assert_no_sorry returnCount
assert_no_sorry outerFour
assert_no_sorry twoContrasts
assert_no_sorry equalSide
assert_no_sorry normalMinor
assert_no_sorry flatMinor
assert_no_sorry hypMinor

end
end ReciprocalSeamV4.ReturnClocks
