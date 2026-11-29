import ObserverPatchHolography.EinsteinBranch.DarkSector
import Mathlib.Util.AssertNoSorry
import Mathlib.Tactic

namespace MamenasVisser.ObservedOverlap

/-- Project an arbitrary fine-label recovery channel onto its public output
    announcing reverse orientation. These four numbers are its conditional
    probabilities of that announcement. -/
theorem two_preparation_recovery_lower (a b c d t : ℝ) (ha : 0 ≤ a)
    (hb : b ≤ 1) (hc : c ≤ 1) (ht : 0 ≤ t) (ht' : t ≤ 1/2) :
    let m := (a+b+c+3*d)/6
    let f := (-a+b+c-d)/3
    4*t/9 ≤ max |m+t*f-(1/2+t)| |m-t*f-(1/2-t)| := by
  dsimp
  set m : ℝ := (a+b+c+3*d)/6
  set f : ℝ := (-a+b+c-d)/3
  have cert : f ≤ 5/9 - 2*(m-1/2)/3 := by
    dsimp [m,f]
    linarith
  have scaled := mul_le_mul_of_nonneg_left cert ht
  by_cases above : 1/2 ≤ m
  · have extra : 0 ≤ (m-1/2)*(1+2*t/3) := mul_nonneg (by linarith) (by linarith)
    calc
      4*t/9 ≤ m-t*f-(1/2-t) := by nlinarith
      _ ≤ |m-t*f-(1/2-t)| := le_abs_self _
      _ ≤ _ := le_max_right _ _
  · have extra : 0 ≤ (1/2-m)*(1-2*t/3) := mul_nonneg (by linarith) (by linarith)
    calc
      4*t/9 ≤ -(m+t*f-(1/2+t)) := by nlinarith
      _ ≤ |m+t*f-(1/2+t)| := neg_le_abs _
      _ ≤ _ := le_max_left _ _

/-- In the unresolved three-member bin, the reference decoder assigns
    one third to yx. Both remaining labels have equal weights and errors. -/
theorem reference_decoder_exact_tv (t : ℝ) :
   let reverseErr := (1/6+t/3)-(1/2-t/3)/3
   let forwardErr := (1/6-t/3)-(1/2-t/3)/3
   (|reverseErr| + 2*|forwardErr|)/2 = 4*|t|/9 := by
  dsimp
  have h₁ : (1/6+t/3)-(1/2-t/3)/3 = (4/9)*t := by ring
  have h₂ : (1/6-t/3)-(1/2-t/3)/3 = (-2/9)*t := by ring
  rw [h₁,h₂,abs_mul,abs_mul]
  norm_num
  ring

/-- One extra answer distinguishes the reverse member of the triple.
    The remaining two forward members can be recovered by a fair coin. -/
theorem refined_forward_recovery (t : ℝ) :
    ((1/6-t/3)+(1/6-t/3))/2 = 1/6-t/3 := by ring

/-- Ordinary contact calibration combines two single-end substitutions.
    The connected change cancels at the independently fixed weight. -/
theorem ordinary_connected_cancel (u v : ℝ) (hv : v ≠ 0) :
    (u-v)-((u-v)/v)*v = 0 := by field_simp; ring

/-- The proposed common price predicts one third of the ordinary work
    for the fixed-marginal source when its entropy slope is one third. -/
theorem common_work_prediction (ordinary overlap price entropy : ℝ)
    (ho : ordinary = price*entropy) (hh : overlap = price*(entropy/3)) :
    overlap = ordinary/3 := by rw [ho,hh]; ring

/-- Conditioning on all three line readings preserves the unconditioned
    mean. The source preparation has equal forward and reverse weights. -/
theorem all_lines_zero (r₁ r₂ r₃ w₁ w₂ w₃ gain : ℝ)
    (total : w₁+w₂+w₃=1) (rev : w₁*r₁+w₂*r₂+w₃*r₃=1/2) :
    gain*(w₁*(r₁-1/2)+w₂*(r₂-1/2)+w₃*(r₃-1/2))=0 := by
  have h : w₁*(r₁-1/2)+w₂*(r₂-1/2)+w₃*(r₃-1/2) = 0 := by linarith
  rw [h,mul_zero]

/-- Every perturbation preserving both complete one-port inventories on
    the six unlike labels has the single oriented-cycle degree of freedom. -/
theorem six_label_cycle (xy xz yx yz zx zy : ℝ)
    (a : xy+xz=0) (b : yx+yz=0) (c : zx+zy=0)
    (d : yx+zx=0) (e : xy+zy=0) :
    xz= -xy ∧ yx= -xy ∧ yz=xy ∧ zx=xy ∧ zy= -xy := by
  constructor
  · linarith
  constructor
  · linarith
  constructor
  · linarith
  constructor <;> linarith

/-- Both signs of the physical first repair are kept in the archived
    binary-sector experiment. Their mean log score has this closed form. -/
theorem all_sector_signs_information :
    (1/2:ℝ)*Real.log (4/3)+(1/4)*Real.log (2/3)+(1/4)*Real.log 2 =
      (3/4)*Real.log (4/3) := by
  have h : Real.log (2/3:ℝ)+Real.log 2 = Real.log (4/3) := by
    rw [←Real.log_mul (by norm_num) (by norm_num)]
    congr 1
    ring
  linarith

/-- Score all cells, including equal-sector cells, against holding only the
    first repair quiet. Ordinary subsequent service is common to both laws. -/
theorem fair_contact_effect (unlike quiet live same : ℝ) :
    ((1-unlike)*same+unlike*(quiet+live)/2)-((1-unlike)*same+unlike*quiet) =
      unlike*live/2-unlike*quiet/2 := by ring

assert_no_sorry fair_contact_effect
assert_no_sorry all_sector_signs_information
assert_no_sorry six_label_cycle
assert_no_sorry two_preparation_recovery_lower
assert_no_sorry reference_decoder_exact_tv
assert_no_sorry refined_forward_recovery
assert_no_sorry ordinary_connected_cancel
assert_no_sorry common_work_prediction
assert_no_sorry all_lines_zero
assert_no_sorry OPH.EinsteinBranch.overlap_response_difference_bound
assert_no_sorry OPH.EinsteinBranch.inward_acceleration_of_extra_mass

end MamenasVisser.ObservedOverlap
