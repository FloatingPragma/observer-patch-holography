import Mathlib.Tactic
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Util.AssertNoSorry

/-! Quantities compared by the two birth owners, their common earlier
neighbour and the witness at its next booked contact. The input is a
portfolio of observed sign agreements, conditional on both births. -/
namespace OPH.ReciprocalSeam.ObserverComparisons
noncomputable section

/-- Conditional on agreement, the common guard can be an extreme stock in
one of six equally weighted options. Opposition requires an opening single. -/
def missing (x : ℝ) : ℝ := x*(1/6)+(1-x)*0
def delivered (x : ℝ) : ℝ := 1-missing x
def ordinary : ℝ := 6/11

theorem two_counter_prediction :
    delivered (3/4) / delivered ordinary = 77/80 ∧
    missing (3/4) - missing ordinary = 3/88 := by
  norm_num [delivered, missing, ordinary]

/-- One half matches the exterior challenger, one half then carries three
thirds of charge. The meter reads half the squared change in outward flux. -/
def markedTransfer (x : ℝ) : ℝ := missing x*(1/2)*(1/2)*(3^2/2)

theorem local_source_meter (x y : ℝ) :
    markedTransfer x - markedTransfer y = (3/16)*(x-y) ∧
    delivered y - delivered x = (8/9)*(markedTransfer x - markedTransfer y) := by
  constructor <;> simp only [markedTransfer, delivered, missing] <;> ring

/-- The opening probability is proportional to five to the number of guard
singles. The four terminal endpoints begin extreme on every accepted word. -/
theorem opening_score (ext : ℕ) :
    -Real.log ((25:ℝ)/132 / 5^ext) =
      -Real.log ((25:ℝ)/132) + ext * Real.log 5 := by
  rw [Real.log_div (by norm_num) (by positivity), Real.log_pow]
  ring

/-- Entropy change with the native conditional word weights fixed. ce and co
are the conditional entropies in the agreement and opposition bins. -/
def wordEntropy (x ce co : ℝ) :=
  -x*Real.log x -(1-x)*Real.log (1-x) + x*ce + (1-x)*co

def informationRemainder (x q : ℝ) :=
  x*Real.log (x/q)+(1-x)*Real.log ((1-x)/(1-q))

theorem finite_entropy_read (x q ce co : ℝ)
    (hx : 0 < x) (hx' : x < 1) (hq : 0 < q) (hq' : q < 1)
    (slope : Real.log (1-q)-Real.log q + ce-co = Real.log 5/6) :
    wordEntropy x ce co - wordEntropy q ce co + informationRemainder x q =
      (8 * Real.log 5 / 9) * (markedTransfer x - markedTransfer q) := by
  unfold informationRemainder
  rw [Real.log_div hx.ne' hq.ne', Real.log_div (by linarith) (by linarith),
      (local_source_meter x q).1]
  unfold wordEntropy
  linear_combination (x-q)*slope

/-- In the ordinary birth register the eight agreement words have total
weight 72. There are four opposition words of total weight 60. An opening
single contributes log 5 to the log weight. The weighted sums of guard singles
are 120 and 110, respectively. -/
def agreeEntropy : ℝ := Real.log 72 - (120/72)*Real.log 5
def opposeEntropy : ℝ := Real.log 60 - (110/60)*Real.log 5

theorem native_entropy_meter (x : ℝ) (hx : 0 < x) (hx' : x < 1) :
    wordEntropy x agreeEntropy opposeEntropy -
      wordEntropy ordinary agreeEntropy opposeEntropy + informationRemainder x ordinary =
        (8 * Real.log 5 / 9) * (markedTransfer x - markedTransfer ordinary) := by
  apply finite_entropy_read x ordinary agreeEntropy opposeEntropy hx hx'
      (by norm_num [ordinary]) (by norm_num [ordinary])
  have balance : Real.log (1-ordinary) + Real.log 72 =
      Real.log ordinary + Real.log 60 := by
    rw [← Real.log_mul (by norm_num [ordinary]) (by norm_num),
        ← Real.log_mul (by norm_num [ordinary]) (by norm_num)]
    norm_num [ordinary]
  unfold agreeEntropy opposeEntropy
  linear_combination balance

/-- No common rate assignment can match both co-located normalized counters
more accurately than the half-separation of their measured response laws. -/
theorem common_clock_error (rate err : ℝ) (opp : |1-rate| ≤ err)
    (marks : |77/80-rate| ≤ err) : 3/160 ≤ err := by
  rcases abs_le.mp opp with ⟨_,hi⟩
  rcases abs_le.mp marks with ⟨lo,_⟩
  linarith

/-- A universal inward change in the same oriented signed load observable
cannot reproduce the two complementary responses at nonzero agreement. -/
theorem opposite_load_error (x rate err : ℝ)
    (vac : |x/12-rate| ≤ err) (dbl : |-x/12-rate| ≤ err) :
    x/12 ≤ err := by
  rcases abs_le.mp vac with ⟨_,hi⟩
  rcases abs_le.mp dbl with ⟨lo,_⟩
  linarith

assert_no_sorry two_counter_prediction
assert_no_sorry local_source_meter
assert_no_sorry opening_score
assert_no_sorry finite_entropy_read
assert_no_sorry native_entropy_meter
assert_no_sorry common_clock_error
assert_no_sorry opposite_load_error

end
end OPH.ReciprocalSeam.ObserverComparisons
