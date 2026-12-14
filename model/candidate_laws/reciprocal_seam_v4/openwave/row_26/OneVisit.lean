import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Scalar part of the one-visit experiment. The four-basis measurement
identities and the permutation and turn identities are inputs. -/

namespace ReciprocalSeam.OneVisit

/-- The three match rates on reports (a,b,c) are for ab, ac and bc.
The odd rates are for pairs 13, 12 and 23 respectively. -/
def Readings (u r h o m i : ℝ) : Prop :=
  u = (1-i)/2 ∧ r = (3-m)/4 ∧ h = u/2 + (1-o)/4

theorem decode {u r h o m i : ℝ} :
    Readings u r h o m i ↔ o = 1+2*u-4*h ∧ m = 3-4*r ∧ i = 1-2*u := by
  unfold Readings
  constructor <;> rintro ⟨a,b,c⟩ <;> refine ⟨?_,?_,?_⟩ <;> linarith

theorem unique {u r h o m i o' m' i' : ℝ}
    (a : Readings u r h o m i) (b : Readings u r h o' m' i') :
    o = o' ∧ m = m' ∧ i = i' := by
  obtain ⟨rfl,rfl,rfl⟩ := decode.mp a
  obtain ⟨rfl,rfl,rfl⟩ := decode.mp b
  exact ⟨rfl,rfl,rfl⟩

/-- Let cⱼ be i/4 times the expected commutator of the left and right
swaps on the triple centred at j. The reflection of 012 reverses c₁.
B stationarity equates the odd rate on 12 after turning 01 to its
value after the inverse turn on 23. Path reversal gives the other half. -/
theorem chirality {o m c₁ c₂ c₃ c₄ : ℝ}
    (reflect : c₁ = -c₁)
    (stationary : (m+o)/2+c₁ = (m+o)/2+c₂)
    (reversePath : c₃ = -c₂ ∧ c₄ = -c₁) :
    c₁ = 0 ∧ c₂ = 0 ∧ c₃ = 0 ∧ c₄ = 0 := by
  obtain ⟨a,b⟩ := reversePath
  refine ⟨?_,?_,?_,?_⟩ <;> linarith

/-- Sum the six mirrored site scores after the commutators vanish. -/
def score (o m i : ℝ) : ℝ := 2*(2*o + (2*o+m) + (o+m+i))

theorem total {u r h o m i : ℝ} (a : Readings u r h o m i) :
    score o m i = 24 + 16*u - 16*r - 40*h := by
  obtain ⟨hu,hr,hh⟩ := a
  unfold score
  linarith

theorem contrast {u r h o m i u' r' h' o' m' i' : ℝ}
    (a : Readings u r h o m i) (b : Readings u' r' h' o' m' i') :
    score o' m' i' - score o m i = 16*(u'-u) - 16*(r'-r) - 40*(h'-h) := by
  linarith only [total a, total b]

/-- One score estimate, or a contrast if the three differences themselves
are known to this accuracy. Two separately estimated scores cost twice this. -/
theorem error {u r h o m i du dr dh ε : ℝ}
    (a : Readings u r h o m i)
    (hu : |du-u| ≤ ε) (hr : |dr-r| ≤ ε) (hh : |dh-h| ≤ ε) :
    |(24 + 16*du - 16*dr - 40*dh) - score o m i| ≤ 72*ε := by
  obtain ⟨ul,uu⟩ := abs_le.mp hu
  obtain ⟨rl,ru⟩ := abs_le.mp hr
  obtain ⟨hl,hv⟩ := abs_le.mp hh
  rw [total a]
  apply abs_le.mpr
  constructor <;> linarith

assert_no_sorry decode
assert_no_sorry unique
assert_no_sorry chirality
assert_no_sorry total
assert_no_sorry contrast
assert_no_sorry error

end ReciprocalSeam.OneVisit
