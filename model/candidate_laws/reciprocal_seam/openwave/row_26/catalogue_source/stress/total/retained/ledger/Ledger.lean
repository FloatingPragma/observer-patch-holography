import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! One-port balance for the signed work comparison.
All forces, momenta and work below refer to differences. -/
namespace ReciprocalSeam.EnclosedWork
set_option autoImplicit false
open scoped BigOperators

/-- The work at the two charges and half the work at each end of the seam
differ by an antisymmetric transfer. -/
theorem transfer (u v f : ℝ) :
    u*f/12 - (u-v)*f/24 = (u+v)*f/24 ∧
    -v*f/12 - (u-v)*f/24 = -(u+v)*f/24 := by
  constructor <;> ring

/-- c2 electric and magnetic work changes. Take the three incidence
sums below as C B', Cᵀ E, Cᵀ E' and use face area A. Assign the full
mixed term to the face. The two right sides use the same edge payment. -/
theorem local_current (e e' b b' h a cb' ce ce' : ℝ)
    (electric : e' - e = h*cb') (magnetic : a*(b'-b) = -h*ce) :
    e'^2 - e^2 = h*(e'+e)*cb' ∧
    (a*b'^2 - h*b'*ce') - (a*b^2 - h*b*ce) = -h*b'*(ce'+ce) := by
  constructor
  · calc
      _ = (e'-e)*(e'+e) := by ring
      _ = _ := by rw [electric]; ring
  · calc
      _ = a*(b'-b)*(b'+b) - h*b'*ce' + h*b*ce := by ring
      _ = _ := by rw [magnetic]; ring

/-- For one momentum component, a single external point force must
vanish when the internal forces sum to zero and the momenta do not change.
This includes support forces in the balance. -/
theorem one_port {V : Type*} [Fintype V] [DecidableEq V]
    (p q internal x : V → ℝ) (gate : V) (force : ℝ)
    (reciprocity : ∑ i, internal i = 0)
    (balance : ∀ i, q i - p i = internal i + if i = gate then force else 0)
    (fixed : ∀ i, q i = p i) :
    force = 0 ∧ ∑ i, x i * internal i = 0 := by
  have h := Finset.sum_congr (s₁ := (Finset.univ : Finset V)) rfl (fun i _ => balance i)
  rw [Finset.sum_add_distrib, reciprocity] at h
  have hf : force = 0 := by simpa [fixed] using h.symm
  have hz : ∀ i, internal i = 0 := by
    intro i
    simpa [fixed, hf] using (balance i).symm
  exact ⟨hf, by simp [hz]⟩

/-- If the same cut is used for energy balance at launch and for the
stationary exterior, complete pressure cancellation leaves only imports
plus the residual of the independently required field equation. -/
theorem contour (work store imports pressure flux κ residual : ℝ)
    (energy : work + store = imports)
    (balance : pressure = 0)
    (poisson : flux = κ*((work + store) + pressure)/2 + residual) :
    flux = κ*imports/2 + residual := by
  rw [poisson, energy, balance, add_zero]

theorem strict_sign (mass hidden residual : ℝ)
    (budget : mass = 25/1224 + hidden + residual)
    (resolution : |hidden| + |residual| < 25/1224) : 0 < mass := by
  linarith [neg_abs_le hidden, neg_abs_le residual]

/-- The second launch moment matters when testing a cubic reading. -/
theorem cube (u v m n p a b : ℝ) :
    (3*u^2*m + 3*u*n + a - (3*v^2*m + 3*v*n + a)) -
    (3*u^2*m + 3*u*p + b - (3*v^2*m + 3*v*p + b)) =
        3*(u-v)*(n-p) := by ring

assert_no_sorry local_current
assert_no_sorry transfer
assert_no_sorry one_port
assert_no_sorry contour
assert_no_sorry strict_sign
assert_no_sorry cube
end ReciprocalSeam.EnclosedWork
