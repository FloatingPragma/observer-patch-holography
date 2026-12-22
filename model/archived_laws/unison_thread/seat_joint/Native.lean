import Mathlib.Data.Real.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Two disjoint odd feeder contacts of the same load sum, followed by
a common last contact. Check the protected inputs and the order on
the delivered histories. The recorded word is the entire last load
comparison. Its joint extension includes the measured offer winner,
even when the sum is even. Later records and hand signs are outside
this finite register.

A pure setting has independent feeder signs conditional on its
preparation. Mixing opposite polarities balances both marginals
while retaining a product moment. In the balanced family f is the
chance of equal inputs. The last offer direction is independent
and fair. Probabilities below are distributional statements.
-/

namespace Thread.Native

/-- A fair odd split puts the extra unit at the lower home when w is true. -/
def after (a b : ℕ) (w : Bool) := (a + b + (if w then 1 else 0)) / 2

def word (a b : ℕ) (w : Bool) :=
  let x := after a b w
  27 * a + 9 * b + 3 * x + (a + b - x)

def inputs (k : ℕ) := [k,k+1]

def reports (k : ℕ) : List (ℕ × Bool) :=
  (inputs k).flatMap fun a => (inputs k).flatMap fun b =>
    [false,true].map fun w => (word a b w, w)

def words (k : ℕ) := (reports k).map Prod.fst

theorem vacancy :
    (reports 0).Nodup ∧ (reports 0).length = 8 ∧
    [0,40,10,12,28,30].map (fun i => (words 0).count i) = [2,2,1,1,1,1] := by
  decide +kernel

theorem double :
    (reports 1).Nodup ∧ (reports 1).length = 8 ∧
    [40,80,50,52,68,70].map (fun i => (words 1).count i) = [2,2,1,1,1,1] := by
  decide +kernel

/-- Equal inputs never move the load. For different inputs exactly one
winner transfers a unit. This also checks the sign of that gain. -/
theorem changes : ∀ k ∈ [0,1], ∀ a ∈ inputs k, ∀ b ∈ inputs k,
    (a = b → after a b false = a ∧ after a b true = a) ∧
    (a < b → after a b false = a ∧ after a b true = a+1) ∧
    (b < a → after a b false + 1 = a ∧ after a b true = a) := by
  decide +kernel

noncomputable section

def pos (x : ℝ) := (1 + x) / 2

/-- In a balanced polarity pair the conditional means are (x,y) and
(-x,-y). The equations are the probabilities ++, --, +-, -+. -/
theorem balanced (x y : ℝ) :
    let f := (1 + x * y) / 2
    (pos x * pos y + pos (-x) * pos (-y)) / 2 = f / 2 ∧
    (pos (-x) * pos (-y) + pos x * pos y) / 2 = f / 2 ∧
    (pos x * pos (-y) + pos (-x) * pos y) / 2 = (1 - f) / 2 ∧
    (pos (-x) * pos y + pos x * pos (-y)) / 2 = (1 - f) / 2 := by
  dsimp [pos]
  constructor
  · ring
  constructor
  · ring
  constructor <;> ring

/-- Two equal-input words have mass f/2 each. Each of the four
unequal-input words has mass (1-f)/4. -/
def entropy (f : ℝ) :=
  -f * Real.log (f / 2) - (1-f) * Real.log ((1-f) / 4)

def openness (f : ℝ) := f * Real.log 2

theorem reference :
    (1/2 : ℝ) / 2 = 2 / 8 ∧ (1 - (1/2 : ℝ)) / 4 = 1 / 8 := by
  constructor <;> ring

theorem total {f : ℝ} (lo : 0 < f) (hi : f < 1) :
    entropy f + openness f =
      Real.log 8 + f * (Real.log (1 / 2) - Real.log f) +
        (1-f) * (Real.log (1 / 2) - Real.log (1-f)) := by
  have h4 : Real.log 4 = Real.log 2 + Real.log 2 := by
    rw [← Real.log_mul (by norm_num) (by norm_num)]
    norm_num
  have h8 : Real.log 8 = Real.log 4 - Real.log (1 / 2) := by
    rw [← Real.log_div (by norm_num) (by norm_num)]
    norm_num
  have g : 0 < 1 - f := by linarith
  unfold entropy openness
  rw [Real.log_div lo.ne' (by norm_num), Real.log_div g.ne' (by norm_num), h8, h4]
  ring

theorem stock {f : ℝ} (lo : 0 < f) (hi : f < 1) :
    entropy f + openness f ≤ Real.log 8 := by
  have small : ∀ x : ℝ, 0 < x →
      x * (Real.log (1 / 2) - Real.log x) ≤ 1 / 2 - x := by
    intro x hx
    have aux := Real.log_le_sub_one_of_pos
      (show 0 < (1 / 2) / x by positivity)
    rw [Real.log_div (by norm_num) hx.ne'] at aux
    apply (mul_le_mul_of_nonneg_left aux hx.le).trans
    rw [mul_sub, mul_one, mul_div_cancel₀ _ hx.ne']
  rw [total lo hi]
  linarith [small f lo, small (1-f) (by linarith)]

theorem saturated : entropy (1 / 2) + openness (1 / 2) = Real.log 8 := by
  rw [total (by norm_num) (by norm_num), show (1 : ℝ) - 1 / 2 = 1 / 2 by norm_num]
  ring

theorem entropySlope : HasDerivAt entropy (-Real.log 2) (1/2) := by
  have x := hasDerivAt_id' (𝕜 := ℝ) (1/2)
  have y := x.const_sub 1
  have aux := (x.neg.mul ((x.div_const 2).log (by norm_num))).sub
    (y.mul ((y.div_const 4).log (by norm_num)))
  have h : Real.log ((1 - 1 / 2) / 4) = Real.log ((1 / 2) / 2) - Real.log 2 := by
    rw [← Real.log_div (by norm_num) (by norm_num)]
    norm_num
  convert aux using 1
  dsimp
  rw [h]
  ring

/-- Mean of the squared central gain J from the native transfer table.
There is one positive and one negative gain, each of mass (1-f)/4. -/
def movement (f : ℝ) := (1-f)/4 + (1-f)/4

theorem price (f : ℝ) :
    openness f = (1 - 2 * movement f) * Real.log 2 := by
  unfold openness movement
  ring

/-- Conditional squared closing reading. The pre-gain centre m and the
variance v of the independent, zero-mean meter error are held fixed.
The last fair choice is independent of that error. -/
def meter (m v f : ℝ) :=
  f * (m ^ 2 + v) + (1-f)/4 *
    ((m ^ 2 + v) + ((m+1)^2 + v) + ((m-1)^2 + v) + (m ^ 2 + v))

theorem response (m v f : ℝ) :
    meter m v f = m ^ 2 + v + movement f := by
  unfold meter movement
  ring

/-- At the central normalization C²/12 the common offsets cancel across
settings. The equality concerns means. Physical work needs calibration. -/
theorem kinetic (m v f g : ℝ) :
    openness f - openness g = -24 * Real.log 2 *
      (meter m v f / 12 - meter m v g / 12) := by
  rw [price, price, response, response]
  ring

assert_no_sorry vacancy
assert_no_sorry double
assert_no_sorry changes
assert_no_sorry balanced
assert_no_sorry reference
assert_no_sorry total
assert_no_sorry stock
assert_no_sorry saturated
assert_no_sorry entropySlope
assert_no_sorry price
assert_no_sorry response
assert_no_sorry kinetic

end
end Thread.Native
