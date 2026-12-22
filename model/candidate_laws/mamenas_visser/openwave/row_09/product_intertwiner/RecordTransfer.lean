import Mathlib

namespace OPH.MamenasVisser.ProductIntertwiner

/-- Source-step intertwining extends to every finite exposure. -/
theorem power_intertwining {n m : Type*} [Fintype n] [Fintype m]
    [DecidableEq n] [DecidableEq m]
    (A : Matrix n n ℂ) (B : Matrix m m ℂ) (V : Matrix n m ℂ)
    (step : A*V=V*B) (k : ℕ) : A^k*V=V*B^k := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [pow_succ', pow_succ, Matrix.mul_assoc, ih]
    calc
      A * (V * B^k) = (A*V)*B^k := (Matrix.mul_assoc _ _ _).symm
      _ = (V*B)*B^k := by rw [step]
      _ = V * B^(k+1) := by rw [Matrix.mul_assoc, ← pow_succ']

/-- A calibrated compressed effect gives the same complete record quadratic
    form for the original source and its isometric completion. -/
theorem record_compression {n m : Type*} [Fintype n] [Fintype m]
    (V : Matrix n m ℂ) (E : Matrix n n ℂ) (F : Matrix m m ℂ)
    (x : Matrix m Unit ℂ) (effect : V.conjTranspose*E*V=F) :
    (V*x).conjTranspose*E*(V*x)=x.conjTranspose*F*x := by
  calc
    (V*x).conjTranspose*E*(V*x) =
        x.conjTranspose*(V.conjTranspose*E*V)*x := by
      simp only [Matrix.conjTranspose_mul, Matrix.mul_assoc]
    _ = x.conjTranspose*F*x := by rw [effect]

end OPH.MamenasVisser.ProductIntertwiner
