import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Algebra of D's transfer, given the four contrast rows and two
kernel moments verified on the exchange operators in beam_probe.py.
All odd rates below are measured relative to one third. -/
namespace ReciprocalSeamV4.BeamProbe

noncomputable section
variable (u v w j : ℝ)

def early : ℝ := 1/24 - (u+2*v-w)/32 - j/8
def late : ℝ := 11/192 + 9*(u+2*v-w)/256 + j/64
def third : ℝ := 89/1536 + (-5*u+6*v-107*w-68*j)/2048
def fourth : ℝ := 211/12288 + (137*u+2*v+167*w-236*j)/16384

/-- D6 fixes the common reporting gain even if it depends on the source. -/
theorem recover (g : ℝ) (hg : g ≠ 0) :
    5/6 - (9*(g*early u v w j)+8*(g*late u v w j))/(3*(g/3)) = j := by
  unfold early late
  field_simp
  ring

/-- D times are 1+5n from the send. The prompt reading n=0 is excluded. -/
def delay : ℝ := 31+5*(u-10*v+19*w)/32+20*j

theorem moments (total first : ℝ) (ht : total = 1/3)
    (hf : first = 2+(u-10*v+19*w)/96+4*j/3) :
    (total+5*first)/total = delay u v w j := by
  rw [ht, hf]
  unfold delay
  ring

theorem four :
    31 - 948/5*(early u v w j-1/24) - 190*(late u v w j-11/192)
    - 112/5*(third u v w j-89/1536)+512/5*(fourth u v w j-211/12288)
    = delay u v w j := by
  unfold early late third fourth delay
  ring

theorem hidden : delay 0 0 0 (1/24) - delay 0 0 0 (-1/24) = 5/3 := by
  unfold delay
  ring

assert_no_sorry recover
assert_no_sorry moments
assert_no_sorry four
assert_no_sorry hidden

end
end ReciprocalSeamV4.BeamProbe
