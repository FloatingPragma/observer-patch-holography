import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite virial in an arbitrary coordinate on a contact and face partition.
The force impulses are differences on a pair of preparations. -/
namespace ReciprocalSeam.ConfinedForce
set_option autoImplicit false

/-- Sum one coordinate of a momentum impulse against position. The same
identity holds independently on all coordinate projections. -/
theorem moment {S F : Type} [Fintype S] [Fintype F]
    (x : S → ℝ) (y : F → ℝ) (imp : S → F → ℝ)
    (u : S → ℝ) (v : F → ℝ)
    (atS : ∀ i, u i = ∑ j, imp i j)
    (atF : ∀ j, v j = -(∑ i, imp i j)) :
    (∑ i, x i * u i) + (∑ j, y j * v j) =
      ∑ i, ∑ j, (x i - y j)*imp i j := by
  simp only [atS, atF, mul_neg, Finset.mul_sum, sub_mul, Finset.sum_sub_distrib,
    Finset.sum_neg_distrib]
  rw [Finset.sum_comm (f := fun j i => y j * imp i j)]
  ring

/-- A bounded virial readout differs from a common dephased reading by
at most q on either endpoint. The last two terms allow residual impulse
at the boundary and imperfect momentum balance. -/
theorem drift (p h a b d q rim bulk e : ℝ)
    (ha : |a-d| ≤ q) (hb : |b-d| ≤ q)
    (budget : h*p = b-a+rim-bulk)
    (he : |rim| + |bulk| ≤ e) :
    |h*p| ≤ 2*q+e := by
  rcases abs_le.mp ha with ⟨al,au⟩
  rcases abs_le.mp hb with ⟨bl,bu⟩
  have h1 := le_abs_self rim
  have h2 := neg_le_abs rim
  have h3 := le_abs_self bulk
  have h4 := neg_le_abs bulk
  apply abs_le.mpr
  constructor <;> linarith

/-- A nonzero harmonic vanishes when its multiplier is one of the
reciprocal roots of a programmed quadratic factor. -/
theorem harmonic {K : Type} [CommRing K] (z w c : K)
    (hinv : z*w = 1) (hsum : z+w = 2*c) :
    z^2-2*c*z+1 = 0 := by
  rw [← hsum]
  linear_combination -hinv

assert_no_sorry moment
assert_no_sorry drift
assert_no_sorry harmonic
end ReciprocalSeam.ConfinedForce

namespace ReciprocalSeam.ConfinedForce
/-- A quadratic price, after subtracting the same support reference,
has one pumped slope. q and p are unit-vacuum quadratures. The joint
symmetrized mixed moment vanishes in all three evaluations. -/
theorem one_quantum (a b c m K : ℝ)
    (ward : (a*3+b*3+c) - (a+b+c) = m) :
    (a*(1+2*K)+b*(1+2*K)+c) - (a+b+c) = K*m := by
  linear_combination K * ward

/-- A proposed negative pressure of 4332/5 cannot be the entire
contrast on the balanced branch. This is the error required in the
integrated impulse equation per paired interval. -/
theorem compensation (h p total : ℝ) (ht : h = 1/3)
    (hp : p = -(4332/5)) (balance : h*total = 0) :
    total-p = 4332/5 := by
  rw [ht] at balance
  linarith

assert_no_sorry one_quantum
assert_no_sorry compensation
end ReciprocalSeam.ConfinedForce
