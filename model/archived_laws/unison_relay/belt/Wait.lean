import Mathlib.Data.Real.Archimedean
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
# Late responses on a common clock calibration

A gate at local write g is separated from the fourth close by g−4
responder periods. Wall time per responder period is Z. The proposed
causal interpretation supplies a lower travel time D for each leg.
No finite collection of gates proves the unbounded-wait premise below.
-/

namespace UnisonRelay.Belt.Wait

/-- Home 1's impulse can leave a periods before its first close.
Home 11 receives it by its fourth close at wall time x. An exit
at most b local periods before gate g leaves at wall time t.
Home 1 receives a response by close g+3. The budget cancels x. -/
theorem budget {g a b D Z x t : ℝ}
    (outward : 1 - a + D ≤ x)
    (dwell : x + (g - 4 - b)*Z ≤ t)
    (inward : t + D ≤ g + 3) :
    2*D + (g - 4 - b)*Z ≤ g + 2 + a := by
  linarith

/-- Finite test with independent upper bounds on the two advances.
The gain in sensitivity is governed by g−4−B. -/
theorem sensitivity {g a b A B D Z : ℝ}
    (hz : 0 ≤ Z) (sender : a ≤ A) (responder : b ≤ B)
    (clock : 2*D + (g - 4 - b)*Z ≤ g + 2 + a) :
    (g - 4 - B)*(Z - 1) ≤ 6 + A + B - 2*D := by
  linarith [mul_le_mul_of_nonneg_right responder hz]

/-- With at most one early period at each end, the comparison can
be made even without a distance ruler. -/
theorem gate257 {a b D Z : ℝ}
    (hz : 0 ≤ Z) (sender : a ≤ 1) (responder : b ≤ 1)
    (clock : 2*D + (257 - 4 - b)*Z ≤ 257 + 2 + a) :
    (0 ≤ D → Z ≤ 65/63) ∧
    (2888/1000 ≤ D → Z ≤ 15889/15750) := by
  have h := sensitivity hz sender responder clock
  constructor <;> intro hD <;> linarith

/-- Additional interpretation for a static isotropic uniform fluid
with pressure zero at the wall. Here y = sqrt(1−C) and the central
and wall clocks have equal proper periods. -/
theorem gate257_uniform {a b D Z C y : ℝ}
    (hz : 0 ≤ Z) (sender : a ≤ 1) (responder : b ≤ 1)
    (clock : 2*D + (257 - 4 - b)*Z ≤ 257 + 2 + a)
    (mass : y^2 = 1-C) (regular : 1 < 3*y)
    (rate : Z*(3*y-1) = 2*y) :
    (0 ≤ D → C ≤ 536/4761) ∧
    (2888/1000 ≤ D → C ≤ 8911568/261371889) := by
  have top := gate257 hz sender responder clock
  have mul : 0 ≤ 3*y-1 := by linarith
  constructor
  · intro hD
    have low : 65/69 ≤ y := by
      linarith [mul_le_mul_of_nonneg_right (top.1 hD) mul]
    have sq := pow_le_pow_left₀ (by norm_num) low 2
    linarith
  · intro hD
    have low : 15889/16167 ≤ y := by
      linarith [mul_le_mul_of_nonneg_right (top.2 hD) mul]
    have sq := pow_le_pow_left₀ (by norm_num) low 2
    linarith

/-- There are arbitrarily late gates on one stationary calibration.
Travel times may vary and be unknown. Both advances must stay bounded.
This is an independent hypothesis about preparations and readings. -/
def Late (Z A B : ℝ) : Prop :=
  ∀ lower : ℕ, ∃ g : ℕ, lower ≤ g ∧ 5 ≤ g ∧ ∃ a b D : ℝ,
    a ≤ A ∧ b ≤ B ∧ 0 ≤ D ∧ 2*D + ((g:ℝ) - 4 - b)*Z ≤ (g:ℝ) + 2 + a

/-- A calibration with Z > 1 can match only a bounded set of gates. -/
theorem late_rate {Z A B : ℝ} (hz : 0 ≤ Z) (later : Late Z A B) :
    Z ≤ 1 := by
  by_contra! gt
  have pos : 0 < Z-1 := by linarith
  obtain ⟨k,hk⟩ := exists_nat_gt (4 + B + (6 + A + B)/(Z-1))
  obtain ⟨g,hg,_,a,b,D,ha,hb,hd,hc⟩ := later k
  have hkg : (k:ℝ) ≤ (g:ℝ) := Nat.cast_le.mpr hg
  have low : 6 + A + B < ((g:ℝ) - 4 - B)*(Z-1) := by
    apply (div_lt_iff₀ pos).mp
    linarith
  linarith [sensitivity hz ha hb hc]

/-- No positive compactness on the regular uniform-fluid branch under
the extra unbounded-gate hypothesis. No inference about other stresses. -/
theorem late_uniform {Z A B C y : ℝ} (hz : 0 ≤ Z) (later : Late Z A B)
    (mass : y^2 = 1-C) (regular : 1 < 3*y)
    (rate : Z*(3*y-1) = 2*y) :
    C ≤ 0 := by
  have low : 1 ≤ y := by
    linarith [mul_le_mul_of_nonneg_right (late_rate hz later)
      (show 0 ≤ 3*y-1 by linarith)]
  linarith [pow_le_pow_left₀ zero_le_one low 2]

/-- The same limit holds more generally if the stationary lapse
comparison of Belt.lapse_comparison is available, after normalizing
to the central clock. -/
theorem late_ordered {Z A B C : ℝ} (hz : 0 ≤ Z) (later : Late Z A B)
    (comparison : 1 ≤ Z^4 * (1-C)) :
    C ≤ 0 := by
  have h : 0 ≤ 1-C := by
    by_contra! bad
    linarith [mul_nonpos_of_nonneg_of_nonpos (pow_nonneg hz 4) bad.le]
  have p := pow_le_pow_left₀ hz (late_rate hz later) 4
  linarith [mul_le_mul_of_nonneg_right p h]

/-- A separate hollow-shell branch with the shell strictly inside
the wall. At the wall itself equal clocks need not bound the mass. -/
theorem late_shell {Z A B C b : ℝ} (hz : 0 ≤ Z) (later : Late Z A B)
    (outside : C < b) (inside : b < 1)
    (rate : Z^2*(b-C) = b*(1-C)) :
    C ≤ 0 := by
  have p := pow_le_pow_left₀ hz (late_rate hz later) 2
  have h := mul_le_mul_of_nonneg_right p (sub_nonneg.mpr outside.le)
  apply le_of_mul_le_mul_right _ (sub_pos.mpr inside)
  linarith

assert_no_sorry budget
assert_no_sorry sensitivity
assert_no_sorry gate257
assert_no_sorry gate257_uniform
assert_no_sorry late_rate
assert_no_sorry late_uniform
assert_no_sorry late_ordered
assert_no_sorry late_shell

end UnisonRelay.Belt.Wait
