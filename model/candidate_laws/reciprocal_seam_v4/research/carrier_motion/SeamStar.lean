import Mathlib.Data.Real.Basic
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.SeamStar

/-- One calibrated receiver row, including a difference in residence time.
The two pilot readings are -j+h and -j+h+g. -/
theorem twoCuts (j h g q t : ℝ) :
    let first := -j*q+h*t
    let next := (h-j)*q+g*t
    let one := -j+h
    let two := -j+h+g
    next = one*q+(two-one)*t ∧ first = -j*q+(one+j)*t := by
  dsimp
  constructor <;> ring

/-- The finite linear combination retains its residual on the timing term. -/
theorem cancel (j h g q t f : ℝ) :
    9*((h-j)*q + g*t) - f*(-j*q+h*t) =
    ((f-9)*j+9*h)*q + (9*g-f*h)*t := by ring

theorem hub (x y z : ℝ) :
    let a := 4*x-y-z
    let b := 4*y-x-z
    let c := 4*z-x-y
    (a+(a+b+c)/2)/5=x ∧ (b+(a+b+c)/2)/5=y ∧
    (c+(a+b+c)/2)/5=z := by
  dsimp
  refine ⟨?_, ?_, ?_⟩ <;> ring

theorem hidden (x y z t : ℝ) :
    (z+t)-(x+t)=z-x ∧ (z+t)-(y+t)=z-y := by
  constructor <;> ring

theorem oneMore (x y z a b c : ℝ) (left : z-x=c-a)
    (right : z-y=c-b) (extra : z=c) : x=a ∧ y=b ∧ z=c := by
  refine ⟨?_, ?_, extra⟩ <;> linarith

theorem quiet (x y z : ℝ) (p : x*z=0)
    (first : z-x=0) (second : z-y=0) : x=0 ∧ y=0 ∧ z=0 := by
  have hz : z=0 := by
    nlinarith [congrArg (fun a : ℝ => a * z) first]
  exact ⟨by linarith, by linarith, hz⟩

theorem sparse (x y z a b c : ℝ)
    (xy : x*y=0) (xz : x*z=0) (yz : y*z=0)
    (ab : a*b=0) (ac : a*c=0) (bc : b*c=0)
    (left : z-x=c-a) (right : z-y=c-b) : x=a ∧ y=b ∧ z=c := by
  have split (r s t : ℝ) (a : r*s=0) (b : r*t=0) (c : s*t=0) :
      (r=0 ∧ s=0) ∨ (r=0 ∧ t=0) ∨ (s=0 ∧ t=0) := by
    rcases mul_eq_zero.mp a with h|h
    · rcases mul_eq_zero.mp c with j|j
      · exact Or.inl ⟨h,j⟩
      · exact Or.inr (Or.inl ⟨h,j⟩)
    · rcases mul_eq_zero.mp b with j|j
      · exact Or.inl ⟨j,h⟩
      · exact Or.inr (Or.inr ⟨h,j⟩)
  apply oneMore x y z a b c left right
  rcases split x y z xy xz yz with ⟨h,i⟩|⟨h,i⟩|⟨h,i⟩ <;>
    rcases split a b c ab ac bc with ⟨p,q⟩|⟨p,q⟩|⟨p,q⟩ <;> linarith

theorem area (a b c g : ℝ) :
    let x := a^2
    let y := b^2
    let z := c^2
    let d := -g*a*b
    let e := -g*a*c
    let f := -g*b*c
    x*(y*z-f^2)-d*(d*z-e*f)+e*(d*f-e*y) =
       (a*b*c)^2*(1-2*g)*(1+g)^2 := by
  dsimp
  ring

theorem lengths (x y j k u v r : ℝ) (hx : x ≠ 0) (hk : k ≠ 0) (hv : v ≠ 0)
    (left : x*u = r*j) (right : y*v=r*k) : u/v=j*y/(k*x) := by
  field_simp
  nlinarith [congrArg (fun t : ℝ => t*k) left, congrArg (fun t : ℝ => t*j) right]

/-- One stop with shared records, allowing all three unknown residence terms. -/
theorem oneStop (x y z a b c : ℝ) :
    let p := -x+(2*a-b-c)/9
    let q := -y+(2*b-a-c)/9
    let r := -z+(2*c-a-b)/9
    let u := (c-a)/9
    let v := (c-b)/9
    v-2*u-p = x ∧ u-2*v-q = y ∧ u+v-r = z := by
  dsimp
  refine ⟨?_, ?_, ?_⟩ <;> ring

/-- Affine rank of the successive centres, with arbitrary transfers. -/
theorem volume (Q M : Matrix (Fin 3) (Fin 3) ℝ) :
    (Q * M * Q.transpose).det = Q.det ^ 2 * M.det := by
  rw [Matrix.det_mul, Matrix.det_mul, Matrix.det_transpose]
  ring

assert_no_sorry oneStop
assert_no_sorry volume
assert_no_sorry twoCuts
assert_no_sorry cancel
assert_no_sorry hub
assert_no_sorry hidden
assert_no_sorry oneMore
assert_no_sorry quiet
assert_no_sorry sparse
assert_no_sorry area
assert_no_sorry lengths

end ReciprocalSeamV4.SeamStar
