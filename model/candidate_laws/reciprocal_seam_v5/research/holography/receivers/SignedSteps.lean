import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The same inequalities describe a difference between two reports. The three
near slots may be tested one at a time. All inputs count written entries. -/
namespace ReciprocalSeamV5.SignedSteps
def near (a b u w : ℤ) : ℤ := 14*a - (4*b+u+2*w)
def tag (u w : ℤ) : ℤ := u+2*w

theorem bound (a b u w r : ℤ) (ha : |a| ≤ r) (hb : |b| ≤ r)
    (hu : |u| ≤ r) (hw : |w| ≤ r) : |near a b u w| ≤ 21*r := by
  simp only [near,abs_le] at *
  constructor <;> omega

theorem localStep (a b u w : ℤ) (ha : |a| = 1) (hb : |b| ≤ 1)
    (hu : |u| ≤ 1) (hw : |w| ≤ 1) : 7 ≤ |near a b u w| ∧ |near a b u w| ≤ 21 := by
  refine ⟨?_,bound a b u w 1 ha.le hb hu hw⟩
  have : a = -1 ∨ a = 1 := by
    rw [abs_eq (by decide : (0:ℤ) ≤ 1)] at ha
    exact ha.symm
  simp only [abs_le] at hb hu hw
  have h1 := le_abs_self (near a b u w)
  have h2 := neg_le_abs (near a b u w)
  simp only [near] at *
  omega

theorem registration (a b u w : ℤ) :
    near a b (b+u) (b+w) + tag u w = 7*(2*a-b) := by
  unfold near tag
  ring

theorem signsUnique (a b u w c d s t : ℤ)
    (hu : u = -1 ∨ u = 1) (hw : w = -1 ∨ w = 1)
    (hs : s = -1 ∨ s = 1) (ht : t = -1 ∨ t = 1)
    (h : near a b (b+u) (b+w) = near c d (d+s) (d+t)) :
    u=s ∧ w=t ∧ 2*a-b=2*c-d := by
  unfold near at h
  omega

theorem farFromNear (a b c d : ℤ) (h : 2*a-b=2*c-d) (ha : a=c) : b=d := by omega

theorem nearFromFar (a b c d : ℤ) (h : 2*a-b=2*c-d) (hb : b=d) : a=c := by omega

theorem centreFromMin (a b c : ℤ) :
    min (2*a-b) (2*c-b) = 2*min a c-b := by omega

theorem gainControl :
    7*(1:ℤ) - (4*1+1+2*1)=0 ∧ near 1 1 1 1 = 7 := by decide

assert_no_sorry bound
assert_no_sorry localStep
assert_no_sorry registration
assert_no_sorry signsUnique
assert_no_sorry farFromNear
assert_no_sorry nearFromFar
assert_no_sorry centreFromMin
assert_no_sorry gainControl
end ReciprocalSeamV5.SignedSteps
