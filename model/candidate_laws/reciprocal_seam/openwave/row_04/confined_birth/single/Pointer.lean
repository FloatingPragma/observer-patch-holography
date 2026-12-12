import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.OW04.Pointer

theorem decode (G a b : ℝ) :
    let c := 11*b/9 - a
    (9*(G+a)-11*(G+b)+9*(G+c))/7 = G := by
  dsimp
  ring

theorem response (G e v x y K : ℝ) :
    let x₁ := x + 9*(G+e)/7
    let v₁ := v - 9*K*y/7 - 7*e/9
    let e₁ := e + v₁
    let x₂ := x₁ - 11*(G+e₁)/7
    let v₂ := v₁ + 11*K*y/7 - 7*e₁/9
    let e₂ := e₁ + v₂
    let x₃ := x₂ + 9*(G+e₂)/7
    let v₃ := v₂ - 9*K*y/7
    let a := v - 7*e/9
    let b := a - 7*(e+a)/9
    x₃ - 99*K*y/49 = x + G ∧ e₂ = e+a+b ∧ v₃ = b := by
  dsimp
  constructor
  · ring
  constructor <;> ring

assert_no_sorry decode
assert_no_sorry response
end ReciprocalSeam.OW04.Pointer
