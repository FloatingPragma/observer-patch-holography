import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! A scalar contribution to the independently calibrated contact variance,
the three unlabelled contacts, and conversion of an entropy error to work.
Gaussian and entropy integrals are given in the companion note. -/
namespace ReciprocalSeam.CatalogueSource.Blank
set_option autoImplicit false

theorem visibility (weight l omega : ℝ) :
    648 * ((weight / 4) * (l/18) / omega) = 9 * weight * l / omega := by ring

/-- Scaling by 2 times the blank variance clears the score denominator. -/
noncomputable def scale (v x : ℝ) : ℝ := (x/2)*((v+3)^2-v^2)

theorem shift (a b c : ℝ) :
    scale (-341/204) a + scale (-3/2) b + scale (-59/51) c =
        36*(35/2448)*(-a+2*c) := by
  unfold scale
  ring

theorem slope (a b c s delta : ℝ) (hs : 0 < s) (hx : a+b+c=0) :
    (scale (-341/204) a + scale (-3/2) b + scale (-59/51) c) / (2*s) =
      18/s * (a*(-35/2448+delta)+b*delta+c*(35/1224+delta)) := by
  rw [shift, show c = -a-b by linarith]
  field_simp
  ring

theorem sign (s z : ℝ) (hs : 6 ≤ s) (hb : s ≤ 10)
    (err : |z - (18/s)*(35/816)| ≤ 1/10000) : 0 < z := by
  have pos : 0 < s := by linarith
  have hh : (18:ℝ)/10 ≤ 18/s := by
    rw [le_div_iff₀ pos]
    linarith
  linarith [(abs_le.mp err).1]

theorem transfer_symmetry (s : ℝ) :
    scale (-3/2) s = 0 := by
  unfold scale
  ring

/-- A and B are the two sums on the neighbours of the source.
Far is the rest of the two incident faces. The hypotheses are the
two divergence equations and the sum of the two circulation equations. -/
theorem exterior (v A B far : ℝ) (ha : A=v) (hb : B=v)
    (curl : 2*v+A+B+far=0) :
    9/4*((-1/3)*far/36) = 3*v/36 := by
  linarith

assert_no_sorry exterior
assert_no_sorry visibility
assert_no_sorry shift
assert_no_sorry slope
assert_no_sorry sign
assert_no_sorry transfer_symmetry
end ReciprocalSeam.CatalogueSource.Blank
