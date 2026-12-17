import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.BeamField

/-- At a blank on each pair only the signed term survives. -/
theorem afterThree (x : ℝ) :
    -(1/3)/8 + 3*(1/3)/4 + 3*(1/3)/8 + 3*x/4 =
    1/3 + 3*x/4 := by ring

/-- The two echoes at D, positive preparation less negative preparation. -/
theorem echoes (a b c d : ℝ) :
    (5/6-9*a-8*b)-(5/6-9*c-8*d) = -9*(a-c)-8*(b-d) := by ring

/-- Retain the charge double and both other outputs. B is the
real component of the common interference. C is its coefficient
multiplying the GH odd rate before the final GH. -/
noncomputable def hit (both w k B C x : ℝ) : ℝ :=
  both + w*(k + 2*(B-C*(1/3+3*x/4)))

theorem displacement (both w k B C x y : ℝ) :
    hit both w k B C x - hit both w k B C y = -(3/2)*w*C*(x-y) := by
  unfold hit
  ring

/-- The three numbers are the readings given a vacancy at V, H or G. -/
def reading (v h g p both : ℝ) : ℝ :=
  v*(1-p)+h*(p-both)+g*both

theorem filteredDifference (v h g p q both : ℝ) :
    reading v h g p both - reading v h g q both = (h-v)*(p-q) := by
  unfold reading
  ring

theorem blindFirst (v g p q both : ℝ) :
    reading v v g p both = reading v v g q both := by
  linarith [filteredDifference v v g p q both]

theorem recover (v h g p q both : ℝ) (sep : h ≠ v)
    (matchReadings : reading v h g p both = reading v h g q both) : p=q := by
  have prod := (filteredDifference v h g p q both).symm
  rw [matchReadings, sub_self] at prod
  exact sub_eq_zero.mp ((mul_eq_zero.mp prod).resolve_left (sub_ne_zero.mpr sep))

theorem polar (u p q : ℝ) : (2*u*p-2*u*q)/8 = u*(p-q)/4 := by ring

/-- A clocked pair of electric frequencies distinguishes two source
directions even if the second also responds to the first. -/
theorem twoDirections (a b c x y u v : ℝ) (ha : a ≠ 0) (hc : c ≠ 0)
    (six : a*x=a*u) (eight : b*x+c*y=b*u+c*v) : x=u ∧ y=v := by
  have hx := mul_left_cancel₀ ha six
  rw [hx] at eight
  exact ⟨hx,mul_left_cancel₀ hc (add_left_cancel eight)⟩

/-- Given the parity derivative and independently calibrated fixed-volume
area derivative, the target can be read on the two groups alone. -/
theorem fixedVolume (selected remaining slope entropy : ℝ)
    (transfer : slope=6*(selected-remaining)) :
    slope=3*entropy/10 ↔ selected-remaining=entropy/20 := by
  constructor <;> intro h <;> linarith

/-- After subtracting the referent, the one varying area per vacancy
coefficient has a measurable slope on this one-dimensional family. -/
theorem calibration (area price rate entropy : ℝ)
    (transfer : area=price*rate) :
    area=3*entropy/10 ↔ price*rate=3*entropy/10 := by rw [transfer]

assert_no_sorry twoDirections
assert_no_sorry fixedVolume
assert_no_sorry calibration
assert_no_sorry afterThree
assert_no_sorry echoes
assert_no_sorry displacement
assert_no_sorry filteredDifference
assert_no_sorry blindFirst
assert_no_sorry recover
assert_no_sorry polar
end ReciprocalSeamV4.BeamField
