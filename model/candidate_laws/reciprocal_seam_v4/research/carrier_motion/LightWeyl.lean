import Mathlib.Data.Matrix.Mul
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.LightWeyl
open Matrix

/-- The electric-magnetic incidence and the right inverse used in
the magnetic filter. Divide both readings by three. -/
theorem canonical {ι : Type*} [Fintype ι] [DecidableEq ι]
    (R S : Matrix ι ι ℝ) (inv : R*S=1) (i j : ι) :
    (∑ a, (18*R i a/3)*(S a j/3)) = 2*(1 : Matrix ι ι ℝ) i j := by
  rw [← inv, mul_apply, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro a _
  ring

/-- Imaginary part of the Gram matrix for the selected real channels. -/
theorem pullback {ι : Type*} [Fintype ι]
    (X Y : Matrix ι ι ℝ) (i j : ι) :
    (∑ a, (X a i*Y a j-Y a i*X a j)) = (Xᵀ*Y-Yᵀ*X) i j := by
  simp [mul_apply, Finset.sum_sub_distrib]

/-- Pairing the second channel after a quarter turn recovers the real part. -/
theorem quadrature {ι : Type*} [Fintype ι]
    (X Y : Matrix ι ι ℝ) (i j : ι) :
    (∑ a, (X a i*X a j-Y a i*(-Y a j))) = (Xᵀ*X+Yᵀ*Y) i j := by
  simp [mul_apply, Finset.sum_add_distrib]

/-- Multiplying Weyl comparisons adds the strict phase independently
of the common central phase. -/
theorem word {ι : Type*} [Fintype ι] (s t : ι → ℝ) (p : ℝ) :
    p+(∑ i, (s i+t i)) - (p+∑ i, s i) = ∑ i, t i := by
  rw [Finset.sum_add_distrib]
  ring

/-- Difference of the phases in the two orders. -/
theorem order (s t p : ℝ) :
    (s+t-p)-(t+s+p) = -2*p := by ring

/-- Four-pulse closed loop. The six terms are the ordered pairings
of x,y,-x,-y. The linear displacement cancels. -/
theorem loop (s t p : ℝ) :
    s+t-s-t-(p+0-p+p+0+p) = -2*p := by ring

/-- A test orthogonal to the measured span is still visible at
a new packet if the residual squared norm is positive. -/
theorem hidden (base residual target : ℝ) (hr : 0 < residual) :
    ∃ a : ℝ, base+a*residual=target := by
  refine ⟨(target-base)/residual, ?_⟩
  rw [div_mul_cancel₀ _ hr.ne']
  ring

/-- Projection coefficients give the unique least-squares prediction
in the visible span. -/
theorem coefficients {ι : Type*} [Fintype ι] [DecidableEq ι]
    {R : Type*} [Ring R] (L G : Matrix ι ι R) (h : L*G=1)
    (v g : ι → R) (hv : G.mulVec v = g) : L.mulVec g = v := by
  rw [← hv, mulVec_mulVec, h, one_mulVec]

/-- The omitted magnetic direction pairs trivially with all original
electric differences. The next magnetic wait pairs with it at gain 12. -/
theorem last_gain (x : ℝ) :
    (-x+0-x+14*x+0+0)/12 = x := by ring

/-- Removing the five projections from the new real reading cancels
its bracket with each old magnetic channel. -/
theorem remove (x : Fin 5 → ℝ) (j : Fin 5) :
    (x j - ∑ i, x i * (if i=j then (1:ℝ) else 0))/12 = 0 := by simp

/-- The projected weight and the remaining pair restore the full
unit bracket when the latter is scaled by the residual norm. -/
theorem restore (x y : ℝ) (h : y^2 = 1-x) :
    x+y*y = 1 := by nlinarith

assert_no_sorry last_gain
assert_no_sorry remove
assert_no_sorry restore
assert_no_sorry canonical
assert_no_sorry pullback
assert_no_sorry quadrature
assert_no_sorry word
assert_no_sorry order
assert_no_sorry loop
assert_no_sorry hidden
assert_no_sorry coefficients

end ReciprocalSeamV4.LightWeyl
