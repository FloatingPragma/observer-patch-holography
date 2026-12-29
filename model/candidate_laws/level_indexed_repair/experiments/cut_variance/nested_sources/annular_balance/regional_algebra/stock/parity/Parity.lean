import Mathlib.Analysis.SpecialFunctions.Log.NegMulLog
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Fixed 16-history menu: low bit selects donor 3, upper bits fund 9,4,6.
A tilt changes probabilities, leaving each within-history response fixed. -/
namespace OPH.FourGrantParity

def even (a b c d : Bool) : Bool := ((a == b) == (c == d))

def donor (i : Nat) : Bool := i.testBit 0

def parity (i : Nat) : Bool := even (i.testBit 0) (i.testBit 1) (i.testBit 2) (i.testBit 3)

noncomputable def weight (t : ℝ) (positive : Bool) : ℝ :=
  if positive then (1+t)/16 else (1-t)/16

/-- Omitting any one grant coordinate makes each of the eight remaining
patterns equiprobable, including the complete three-bystander vector. -/
theorem triple_marginals (t : ℝ) (a b c : Bool) :
    weight t (even false a b c) + weight t (even true a b c) = 1/8 ∧
    weight t (even a false b c) + weight t (even a true b c) = 1/8 ∧
    weight t (even a b false c) + weight t (even a b true c) = 1/8 ∧
    weight t (even a b c false) + weight t (even a b c true) = 1/8 := by
  cases a <;> cases b <;> cases c <;> simp [even, weight] <;> ring

/-- The two distinct tilts each have eight positive histories. Native labels
4 and 8 are the sole merged pair at the smallest cut, both negative for both. -/
theorem two_sign_menus :
    ((List.range 16).filter donor).length = 8 ∧
    ((List.range 16).filter parity).length = 8 ∧
    donor 4 = false ∧ donor 8 = false ∧ parity 4 = false ∧ parity 8 = false ∧
    donor 0 ≠ parity 0 := by decide

noncomputable def joint (t : ℝ) : ℝ :=
  8*Real.negMulLog ((1+t)/16) + 8*Real.negMulLog ((1-t)/16)

noncomputable def interior (t : ℝ) : ℝ :=
  8*Real.negMulLog ((1+t)/16) + 6*Real.negMulLog ((1-t)/16) +
    Real.negMulLog (2*((1-t)/16))

noncomputable def openness (t : ℝ) : ℝ := 2*((1-t)/16)*Real.log 2

/-- A single doubleton carrying two negative histories gives this exact
whole-interior entropy and compensating openness in either tilt. -/
theorem one_merged (t : ℝ) : interior t + openness t = joint t := by
  unfold interior openness joint
  rw [Real.negMulLog_mul]
  simp only [Real.negMulLog]
  ring

/-- A complete 16-way observation has zero first variation at the uniform menu. -/
theorem joint_slope : HasDerivAt joint 0 0 := by
  have hp : HasDerivAt (fun t : ℝ => (1+t)/16) (1/16) 0 := by
    convert ((hasDerivAt_const (0:ℝ) 1).add (hasDerivAt_id 0)).div_const 16 using 1
    norm_num
  have hm : HasDerivAt (fun t : ℝ => (1-t)/16) (-1/16) 0 := by
    convert ((hasDerivAt_const (0:ℝ) 1).sub (hasDerivAt_id 0)).div_const 16 using 1
    norm_num
  have p := ((Real.hasDerivAt_negMulLog (x:=(1+(0:ℝ))/16) (by norm_num)).comp (0:ℝ) hp).const_mul (8:ℝ)
  have m := ((Real.hasDerivAt_negMulLog (x:=(1-(0:ℝ))/16) (by norm_num)).comp (0:ℝ) hm).const_mul (8:ℝ)
  convert p.add m using 1
  simp only [add_zero, sub_zero]
  ring

theorem small_cut_slopes :
    HasDerivAt interior (Real.log 2/8) 0 ∧ HasDerivAt openness (-Real.log 2/8) 0 := by
  have op : HasDerivAt openness (-Real.log 2/8) 0 := by
    have h := ((((hasDerivAt_const (0:ℝ) 1).sub (hasDerivAt_id 0)).div_const 16).const_mul 2).mul_const (Real.log 2)
    convert h using 1
    ring
  have diff : interior = fun t => joint t - openness t :=
    funext fun t => eq_sub_of_add_eq (one_merged t)
  refine ⟨?_, op⟩
  rw [diff]
  convert joint_slope.sub op using 1
  ring

assert_no_sorry triple_marginals
assert_no_sorry two_sign_menus
assert_no_sorry one_merged
assert_no_sorry joint_slope
assert_no_sorry small_cut_slopes
end OPH.FourGrantParity
