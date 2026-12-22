import Mathlib.Data.Matrix.Mul
import Mathlib.Data.Complex.Basic
import Mathlib.Tactic

namespace OPH.MamenasVisser.WeakOrder

open Matrix

/-- If a fixed code intertwines two commuting hardware turns with two
anticommuting logical turns whose product is invertible, the code is zero. -/
theorem no_doublet_intertwiner {a b : Type*} [Fintype a] [Fintype b] [DecidableEq b]
    (x y : Matrix a a ℂ) (u v back : Matrix b b ℂ) (encode : Matrix a b ℂ)
    (hardware : x * y = y * x) (logical : u * v = -(v * u))
    (xu : x * encode = encode * u) (yv : y * encode = encode * v)
    (inverse : (u * v) * back = 1) : encode = 0 := by
  have equalOrders : encode * (u * v) = encode * (v * u) := calc
    encode * (u * v) = (encode * u) * v := (Matrix.mul_assoc _ _ _).symm
    _ = (x * encode) * v := by rw [xu]
    _ = x * (encode * v) := Matrix.mul_assoc _ _ _
    _ = x * (y * encode) := by rw [yv]
    _ = (x * y) * encode := (Matrix.mul_assoc _ _ _).symm
    _ = (y * x) * encode := by rw [hardware]
    _ = y * (x * encode) := Matrix.mul_assoc _ _ _
    _ = y * (encode * u) := by rw [xu]
    _ = (y * encode) * u := (Matrix.mul_assoc _ _ _).symm
    _ = (encode * v) * u := by rw [yv]
    _ = encode * (v * u) := Matrix.mul_assoc _ _ _
  have oppose : encode * (u * v) = -(encode * (u * v)) := calc
    encode * (u * v) = encode * (v * u) := equalOrders
    _ = encode * (-(u * v)) := by
      have reverse : v * u = -(u * v) := calc
        v * u = -(-(v * u)) := by
          ext i j
          simp only [Matrix.neg_apply, neg_neg]
        _ = -(u * v) := congrArg (fun m : Matrix b b ℂ => -m) logical.symm
      rw [reverse]
    _ = -(encode * (u * v)) := Matrix.mul_neg _ _
  have vanishes : encode * (u * v) = 0 := by
    ext i j
    have h := congrArg (fun m : Matrix a b ℂ => m i j) oppose
    simp only [Matrix.neg_apply] at h
    change (encode * (u * v)) i j = 0
    linear_combination h / 2
  calc
    encode = encode * 1 := (Matrix.mul_one _).symm
    _ = encode * ((u * v) * back) := by rw [inverse]
    _ = (encode * (u * v)) * back := (Matrix.mul_assoc _ _ _).symm
    _ = 0 := by rw [vanishes, Matrix.zero_mul]

end OPH.MamenasVisser.WeakOrder
