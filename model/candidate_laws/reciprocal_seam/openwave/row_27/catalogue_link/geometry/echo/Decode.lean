import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Two electric comparisons on the joint source and pilot. -/
namespace ReciprocalSeam.CatalogueLink.Decode
set_option autoImplicit false

noncomputable def decoder (a b : ℝ) : ℝ × ℝ := (81*(b-a)/20, (381*b-a)/380)

theorem recover (w x : ℝ) :
    decoder (x-127*w/513) (x-w/1539) = (w,x) := by
  unfold decoder
  apply Prod.ext <;> simp only <;> ring

theorem held (w x : ℝ) :
    9*((x-127*w/513)-(x-w/1539))/20 = -w/9 := by ring

theorem identical (m n k : ℝ) :
    (3*(m+4*k)+4*(n-3*k))/57 = (3*m+4*n)/57 := by ring

/-- One extra direct contact from A tells the two pilots apart. -/
theorem distinguish (m n : ℝ) :
    let a := -m/6
    let x := (3*m+4*n)/57
    (-6*a, (57*x+18*a)/4) = (m,n) := by
  dsimp
  apply Prod.ext <;> simp only <;> ring

assert_no_sorry recover
assert_no_sorry held
assert_no_sorry identical
assert_no_sorry distinguish
end ReciprocalSeam.CatalogueLink.Decode
