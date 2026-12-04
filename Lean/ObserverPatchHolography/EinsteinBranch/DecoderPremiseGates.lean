import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals
import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

/-!
# Two finite observer-readout gates

The first gate works on a declared finite completion instrument, not a
global state. The second concerns what a decoder can infer from its
finite retained prefix, not which late geometry nature realizes.
-/
namespace OPH.EinsteinBranch.DecoderPremiseGates

/-- An input-independent, nonzero herald passes the original record
weights through unchanged after conditioning. -/
theorem flatHerald_preserves_weight (p mass accepted q : ℝ)
    (hm : mass ≠ 0) (hevents : accepted = mass * p) (hconditional : accepted = mass * q) :
    q = p := by
  exact (mul_right_inj' hm).mp (hconditional.symm.trans hevents)

/-- If both word records have the same proper area and volume, their
normalized exchange is an admissible fixed-volume tangent. Zero
entropy-area slope on that exchange forces equal positive weights. -/
theorem stationarity_forces_tied_weights (p q areaP areaQ eta : ℝ)
    (hp : 0 < p) (hq : 0 < q) (ha : areaP = areaQ)
    (h : (-Real.log p + eta * areaP) - (-Real.log q + eta * areaQ) = 0) :
    p = q := by
  apply Real.log_injOn_pos hp hq
  rw [ha] at h
  linarith

/-- The four masks from two independent reference bits visit each of
the four input words exactly once, regardless of the original word.
This licenses a commissioned reset, not autonomous equilibration. -/
theorem independentMask_unique (p q : Bool × Bool) :
    ∃! mask : Bool × Bool, (xor p.1 mask.1, xor p.2 mask.2) = q := by
  rcases p with ⟨p1,p2⟩
  rcases q with ⟨q1,q2⟩
  refine ⟨(xor p1 q1, xor p2 q2), ?_, ?_⟩
  · cases p1 <;> cases p2 <;> cases q1 <;> cases q2 <;> decide
  · rintro ⟨m1,m2⟩ hm
    cases p1 <;> cases p2 <;> cases q1 <;> cases q2 <;> cases m1 <;> cases m2 <;> simp_all

/-- One common bit instead of two does not randomize the parity of the
word even though each endpoint can see a fair marginal. -/
theorem commonMask_retains_parity (a b g : Bool) :
    xor (xor a g) (xor b g) = xor a b := by
  cases a <;> cases b <;> cases g <;> decide

/-- Equal retained records cannot identify distinct observables, even
when each record admits a calibrated effective geometry on its domain. -/
theorem prefix_does_not_identify {World Record Value : Type*}
    (retained : World → Record) (future : World → Value)
    (a b : World) (hprefix : retained a = retained b) (hfuture : future a ≠ future b) :
    ¬ ∃ decode : Record → Value, ∀ w, decode (retained w) = future w := by
  rintro ⟨decode, hdecode⟩
  apply hfuture
  rw [← hdecode a, ← hdecode b, hprefix]

/-- Even two finite horizons can be distinguished if the future optical
budget intervals are disjoint. Equal known optical prefixes cancel. -/
theorem distinct_future_budgets (known floorA ceilB tailA tailB : ℝ)
    (ha : floorA ≤ tailA) (hb : tailB ≤ ceilB) (hgap : ceilB < floorA) :
    known + tailB < known + tailA := by linarith

theorem biased_three_to_one_slope :
    -Real.log (1 / 8 : ℝ) - (-Real.log (3 / 8 : ℝ)) = Real.log 3 := by
  have h := Real.log_div (show (3 / 8 : ℝ) ≠ 0 by norm_num) (show (1 / 8 : ℝ) ≠ 0 by norm_num)
  rw [show (3 / 8 : ℝ) / (1 / 8) = 3 by norm_num] at h
  linarith

open MeasureTheory Set

/-- A sufficient continuation certificate. Here u is elapsed proper
time from the cut on the named observer's FLRW description and f is
the remaining radial optical rate c/a. Independent late exponential
envelopes give an integrable future path budget and its exact enclosure.
Nothing in finitely many records by itself supplies these envelopes. -/
theorem optical_tail_budget (f : ℝ → ℝ) (k hMin hMax : ℝ)
    (hK : 0 < k) (hmin : 0 < hMin) (hmax : 0 < hMax)
    (hm : AEStronglyMeasurable f (volume.restrict (Ioi (0 : ℝ))))
    (hlo : ∀ u > 0, k * Real.exp (-hMax * u) ≤ f u)
    (hhi : ∀ u > 0, f u ≤ k * Real.exp (-hMin * u)) :
    IntegrableOn f (Ioi (0 : ℝ)) ∧
      k / hMax ≤ (∫ u : ℝ in Ioi 0, f u) ∧
      (∫ u : ℝ in Ioi 0, f u) ≤ k / hMin := by
  have ha (h : ℝ) (hp : 0 < h) :
      IntegrableOn (fun u : ℝ => k * Real.exp (-h * u)) (Ioi (0 : ℝ)) :=
    (integrableOn_exp_mul_Ioi (neg_neg_of_pos hp) 0).const_mul k
  have hv (h : ℝ) (hp : 0 < h) :
      (∫ u : ℝ in Ioi 0, k * Real.exp (-h * u)) = k / h := by
    rw [integral_const_mul, integral_exp_mul_Ioi (neg_neg_of_pos hp)]
    simp [div_eq_mul_inv]
  have hl : (fun u : ℝ => k * Real.exp (-hMax * u))
      ≤ᵐ[volume.restrict (Ioi (0 : ℝ))] f :=
    (ae_restrict_mem measurableSet_Ioi).mono hlo
  have hu : f ≤ᵐ[volume.restrict (Ioi (0 : ℝ))] (fun u : ℝ => k * Real.exp (-hMin * u)) :=
    (ae_restrict_mem measurableSet_Ioi).mono hhi
  have hf : IntegrableOn f (Ioi (0 : ℝ)) :=
    (ha hMin hmin).mono' hm (hl.mp (hu.mono fun u high low => by
      rw [Real.norm_eq_abs, abs_of_nonneg (le_trans (by positivity) low)]
      exact high))
  have lower := integral_mono_ae (ha hMax hmax) hf hl
  have upper := integral_mono_ae hf (ha hMin hmin) hu
  rw [hv hMax hmax] at lower
  rw [hv hMin hmin] at upper
  exact ⟨hf,lower,upper⟩

/-- Recorded joint weights from the held, more-agreeing preparation.
This is a declared comparison ensemble, not a repair-selected vacuum. -/
noncomputable def agreementWeight (a b : Bool) : ℝ :=
  if a = b then 3 / 8 else 1 / 8

/-- Either one-record marginal agrees with the independent fair control. -/
theorem one_ended_weights_agree (a : Bool) :
    agreementWeight a false + agreementWeight a true = 1 / 2 ∧
    agreementWeight false a + agreementWeight true a = 1 / 2 := by
  cases a <;> norm_num [agreementWeight]

/-- An observer retaining the two-ended comparison can distinguish the
joint law even though either endpoint alone cannot. -/
theorem joint_agreement_weights_differ :
    agreementWeight false false + agreementWeight true true ≠ (1 / 2 : ℝ) := by
  norm_num [agreementWeight]

/-- A common area-volume calibration for completion weights cannot
assign different completion counts to records with the same geometric
readings. Applying this to an actual proper boundary requires a proof
identifying the measured algebra as the complete edge algebra. -/
theorem equal_geometry_calibration_requires_equal_fibres
    (p q areaP areaQ volumeP volumeQ eta bias vCoeff : ℝ)
    (hp : 0 < p) (hq : 0 < q) (ha : areaP = areaQ) (hv : volumeP = volumeQ)
    (left : Real.log p - eta * areaP = bias + vCoeff * volumeP)
    (right : Real.log q - eta * areaQ = bias + vCoeff * volumeQ) : p = q := by
  apply Real.log_injOn_pos hp hq
  rw [ha, hv] at left
  linarith

/-- Extend a primary path by an initially empty, single or double owner.
The entries count the surviving left-to-right preparations by the load
at the active end. An unread strict service deposits both opposite-load
possibilities in the single sector. A confirmed quiet service omits them. -/
def extendGuardPath (single : ℕ) (quiet : Bool) (x : ℕ × ℕ × ℕ) : ℕ × ℕ × ℕ :=
  (x.1 + x.2.1, single * (x.1 + x.2.1 + x.2.2) +
    (if quiet then 0 else x.1 + x.2.2), x.2.1 + x.2.2)

/-- Every word of quiet and unread interior receipts preserves one
excess completion for the matching orientation. The first terminal
birth has survived its first guard, selecting counts (1, single, 0). -/
theorem guard_path_signed_excess (single : ℕ) (menu : List Bool) :
    let x := menu.foldl (fun w q => extendGuardPath single q w) (1, single, 0)
    x.1 = x.2.2 + 1 := by
  have extend (x : ℕ × ℕ × ℕ) (q : Bool) (hx : x.1 = x.2.2 + 1) :
      (extendGuardPath single q x).1 = (extendGuardPath single q x).2.2 + 1 := by
    change x.1 + x.2.1 = x.2.1 + x.2.2 + 1
    omega
  have allWords (steps : List Bool) (x : ℕ × ℕ × ℕ) (hx : x.1 = x.2.2 + 1) :
      (steps.foldl (fun w q => extendGuardPath single q w) x).1 =
      (steps.foldl (fun w q => extendGuardPath single q w) x).2.2 + 1 := by
    induction steps generalizing x with
    | nil => exact hx
    | cons q qs ih => exact ih _ (extend x q hx)
  exact allWords menu _ rfl

/-- The source weights an unresolved single load by its preparation
multiplicity. Counting the two distinct load completions at agreement
and one at disagreement gives a stationary contrast only at unit
multiplicity. A proper-area reading requires a separate source map. -/
theorem guard_record_stationarity (m : ℝ) (hm : 0 < m) :
    Real.log 2 - Real.log ((m + 1) / m) = 0 ↔ m = 1 := by
  constructor
  · intro h
    have he := Real.log_injOn_pos (by norm_num : (0 : ℝ) < 2)
      (div_pos (by linarith : 0 < m + 1) hm) (sub_eq_zero.mp h)
    have hmul := (eq_div_iff hm.ne').mp he
    linarith
  · rintro rfl
    norm_num

assert_no_sorry guard_path_signed_excess
assert_no_sorry guard_record_stationarity
assert_no_sorry one_ended_weights_agree
assert_no_sorry joint_agreement_weights_differ
assert_no_sorry equal_geometry_calibration_requires_equal_fibres

assert_no_sorry biased_three_to_one_slope
assert_no_sorry optical_tail_budget
assert_no_sorry flatHerald_preserves_weight
assert_no_sorry stationarity_forces_tied_weights
assert_no_sorry independentMask_unique
assert_no_sorry commonMask_retains_parity
assert_no_sorry prefix_does_not_identify
assert_no_sorry distinct_future_budgets

end OPH.EinsteinBranch.DecoderPremiseGates
