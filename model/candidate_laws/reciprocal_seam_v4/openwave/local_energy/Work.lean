import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Tactic.Module
import Mathlib.Util.AssertNoSorry

/-! Noncommutative finite algebra for a single contact. All symbols belong
to one algebra, with outputs pulled back to the input. The common domain,
electric generator identity and face response are analytic premises. -/

namespace ReciprocalSeam.LocalEnergy.Work

noncomputable section

variable {A : Type*} [Ring A] [Algebra ℝ A]

def sym (x y : A) : A := (1 / 2 : ℝ) • (x * y + y * x)

/-- For a projection the two sandwich terms are the two unnormalised
branch readings. This algebraic identity needs no commutation. -/
theorem branches (P l : A) :
    sym P l = (1 / 2 : ℝ) • (l + P*l*P - (1-P)*l*(1-P)) := by
  simp only [sym, sub_mul, mul_sub, one_mul, mul_one]
  module

/-- Polarization for an individual square, even across a noncommuting kick. -/
theorem polar (x y : A) : y*y - x*x = sym (y-x) (y+x) := by
  simp only [sym, sub_mul, mul_add, add_mul, mul_sub]
  module

private theorem shear (x l : A) :
    (x+l)*(x+l) - sym (x+l) l = x*x + sym x l := by
  simp only [sym, add_mul, mul_add]
  module

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- Insert the single active seam's write, or its average, in the field. -/
def write (E : ι → A) (b : ι) (J : ℝ) (p : A) (i : ι) : A :=
  E i + if i = b then J • p else 0

def price (χ : ℝ) (E l : ι → A) (magnetic exchange : A) : A :=
  χ • ((∑ i, (E i * E i - sym (E i) (l i))) + magnetic) + exchange

/-- The magnetic shear finishes at E* + l*. The electric exponential
conserves its own generator. The magnetic square change is the polarized
face response, contracted back onto seams. p is the final tip change and
D its average over that exponential. -/
theorem contact (χ J : ℝ) (b : ι) (p D : A) (E l l' : ι → A)
    (M M' V V' : A)
    (electric : χ • (∑ i, write E b J p i * write E b J p i) + V' =
      χ • (∑ i, E i * E i) + V)
    (magnetic : M' - M = -(∑ i, sym (write E b J D i) (l' i + l i))) :
    price χ (fun i => write E b J p i + l' i) l' M' V' - price χ E l M V =
      (χ * J) • (sym (p-D) (l' b) - sym D (l b)) := by
  have cross :
      (∑ i, sym (write E b J p i) (l' i)) + (∑ i, sym (E i) (l i)) -
      (∑ i, sym (write E b J D i) (l' i + l i)) =
      J • (sym (p-D) (l' b) - sym D (l b)) := by
    rw [← Finset.sum_add_distrib, ← Finset.sum_sub_distrib, Finset.sum_eq_single b]
    · simp only [write, if_true, sym, add_mul, mul_add, sub_mul, mul_sub,
        smul_mul_assoc, mul_smul_comm]
      module
    · intro i _ ne
      simp only [write, if_neg ne, add_zero, sym, add_mul, mul_add]
      module
    · simp
  have m := sub_eq_iff_eq_add.mp magnetic
  have v := eq_sub_of_add_eq' electric
  simp only [price, shear, Finset.sum_add_distrib, Finset.sum_sub_distrib]
  rw [m, v, mul_smul, ← cross]
  module

assert_no_sorry branches
assert_no_sorry polar
assert_no_sorry contact

end

end ReciprocalSeam.LocalEnergy.Work
