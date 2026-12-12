import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

set_option autoImplicit false

namespace ReciprocalSeam.SealedTransfer

/-- A dual certificate on each enrolled link. Summing the linear
term pairs the owner potentials with the measured current cuts. -/
theorem integer_price (d j : ℤ) :
    d * j - d^2 / 4 ≤ j^2 := by
  have quad : 4 * (d*j - j^2) ≤ d^2 := by
    nlinarith [sq_nonneg (2*j - d)]
  omega

/-- Monotonicity above the smallest certified current norm. The
cross term may be adverse anywhere in the allowed dwell window. -/
theorem current_bound (rate r y m a b cost : ℝ)
    (h₁ : m ≤ y) (h₂ : r ≤ m) (h₃ : 0 ≤ rate)
    (herr : -2*r*y ≤ a) (hcost : cost = rate * (y*y + a + b)) :
    rate * (m*m - 2*r*m + b) ≤ cost := by
  rw [hcost]
  apply mul_le_mul_of_nonneg_left _ h₃
  have h₄ : 0 ≤ y + m - 2*r := by linarith
  nlinarith [mul_nonneg (sub_nonneg.mpr h₁) h₄]

/-- Reassigning every interior stock still costs at least the sum
of the nine endpoint caps in the uniform projection. -/
theorem triple_cap (u v w x y z a b c : ℝ)
    (hu : u ≤ x + y + a) (hv : v ≤ x + z + b)
    (hw : w ≤ y + z + c) :
    u + v + w ≤ 2 * (x+y+z) + a+b+c := by
  linarith

/-- No individual triple can use more slack than the entire candidate. -/
theorem pruning (x y z a b c h r : ℝ)
    (hy : b ≤ y) (hz : c ≤ z) (hlow : h ≤ a+b+c)
    (hhigh : x+y+z ≤ r) :
    x-a ≤ r-h := by
  linarith

/-- Coverage includes arbitrary final detector correlations and invalid
trials with zero score. U and V are squared uniform and residual norms.
The weighted norm triangle and the finite search enter as hypotheses. -/
theorem detached (M U V S A B C W : ℝ)
    (mass : M ≤ 1) (components : U + V = M)
    (spectral : S ≤ 8*U + 5*V) (score : 7999999/1000000 ≤ S)
    (uniform : (6882013/10000000)*U ≤ A*A) (nonneg : 0 ≤ A)
    (residual : B*B ≤ 12*V) (tri : A ≤ C+B) (price : C*C ≤ W) :
    68488/100000 ≤ W := by
  have hv : V ≤ 1/3000000 := by linarith
  have hu : 1 - 1/3000000 ≤ U := by linarith
  have ha : 829578/1000000 ≤ A := by nlinarith
  have hb : B ≤ 2/1000 := by nlinarith
  have hc : 827578/1000000 ≤ C := by linarith
  nlinarith

/-- Keeping the charged exterior stock and all outgoing work in the
same ledger gives a necessary minimum supply by all other sources. -/
theorem required_supply (before after other emitted : ℝ)
    (input : before ≤ 60161/100000)
    (output : 68488/100000 ≤ after)
    (balance : before + other = after + emitted)
    (sign : 0 ≤ emitted) :
    8327/100000 ≤ other := by
  linarith

end ReciprocalSeam.SealedTransfer
