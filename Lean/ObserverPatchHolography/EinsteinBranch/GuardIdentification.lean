import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

/-! The two launches compare a signed colour reading at guard 1597173357
and guard 1597173370. All three banks use the same material exposure and
electronics on matched preparations. The third bank conditions the guard
on a single with its ordinary colour weights. The native opening census
supplies the conditional guard weights used below. -/

namespace OPH.ReciprocalSeam.GuardReconstruction
noncomputable section

/-- Mix the signed readings on ordinary single and extreme guard openings. -/
def gain (single extreme extremeFraction : ℝ) : ℝ :=
  (1 - extremeFraction) * single + extremeFraction * extreme

/-- Agreement has twelve shared-extreme fine openings among 72, opposition
has none among 60. The private guard has twelve and ten respectively.
Any common affine electronics response, including a common offset, preserves
the interpolation between the observed private and calibrated single banks. -/
theorem observed_interpolation (x single extreme scale offset : ℝ) :
    let shared := gain single extreme (x * (12/72) + (1-x) * (0/60))
    let privateGain := gain single extreme (x * (12/72) + (1-x) * (10/60))
    scale * shared + offset =
      (1-x) * (scale * single + offset) + x * (scale * privateGain + offset) := by
  dsimp [gain]
  ring

/-- Invert the three recorded gains at any exposure on which the controls
separate. Each bank may use the same unknown gain and offset. -/
theorem recover_agreement (x single priv shared : ℝ)
    (resolved : priv ≠ single) (h : shared = (1-x)*single + x*priv) :
    (shared-single)/(priv-single) = x := by
  apply (div_eq_iff (sub_ne_zero.mpr resolved)).2
  rw [h]
  ring

/-- A source inferred at one exposure predicts the shared reading at a
second exposure. The calibration and electronics may change between panels. -/
theorem held_prediction (x u p s u' p' s' : ℝ)
    (h : s = (1-x)*u + x*p) (h' : s' = (1-x)*u' + x*p') :
    (s'-u')*(p-u) = (p'-u')*(s-u) := by rw [h,h']; ring

/-- Bernhard's commutator census gives the same fourth coefficient for
each opening. The sixth coefficient separates the private and single
controls exactly. It also recovers the source from the shared coefficient. -/
theorem sixth_order_identification (x : ℝ) :
    let single : ℝ := -7/4608
    let extreme : ℝ := -263/4608
    gain single extreme (1/6) - single = -1/108 ∧
      -108 * (gain single extreme (x/6) - single) = x := by
  dsimp [gain]
  constructor <;> ring

/-- A deterministic error budget conditional on simultaneous count bounds
for the three banks. It remains valid for correlated errors and endpoint
mixtures. The denominator is read from the measured controls. -/
theorem count_interval (x u p s U P S eu ep es : ℝ)
    (hx : 0 ≤ x) (hx' : x ≤ 1) (hs : s = (1-x)*u + x*p)
    (hu : |U-u| ≤ eu) (hp : |P-p| ≤ ep) (he : |S-s| ≤ es)
    (resolved : P ≠ U) :
    |(S-U)/(P-U)-x| ≤ (es + (1-x)*eu + x*ep)/|P-U| := by
  have hx0 : 0 ≤ 1-x := sub_nonneg.mpr hx'
  have hd := sub_ne_zero.mpr resolved
  have residual : S-U-x*(P-U) = (S-s) - (1-x)*(U-u) - x*(P-p) := by rw [hs]; ring
  have hlim : |S-U-x*(P-U)| ≤ es + (1-x)*eu + x*ep := by
    rw [residual]
    calc
      _ ≤ |(S-s) - (1-x)*(U-u)| + |x*(P-p)| := abs_sub _ _
      _ ≤ (|S-s| + |(1-x)*(U-u)|) + |x*(P-p)| := by
        exact add_le_add_left (abs_sub _ _) _
      _ ≤ _ := by
        rw [abs_mul, abs_mul, abs_of_nonneg hx0, abs_of_nonneg hx]
        exact add_le_add (add_le_add he (mul_le_mul_of_nonneg_left hu hx0))
          (mul_le_mul_of_nonneg_left hp hx)
  have frac : (S-U)/(P-U)-x = (S-U-x*(P-U))/(P-U) := by
    field_simp
  rw [frac, abs_div]
  exact div_le_div_of_nonneg_right hlim (abs_nonneg _)

/-- The native six-bond meter reports 12/5 plus 243/10 per extreme.
The mean number of extremes is (1+x)/6.
A separate witness counts one terminal mark per shared single. Changes in
these two independent meters follow from the observed colour ratio. -/
theorem predict_other_readings (x y U P S T : ℝ)
    (hx : S = (1-x)*U + x*P) (hy : T = (1-y)*U + y*P) (r : P ≠ U) :
    let dx := (S-T)/(P-U)
    (12/5+(243/10)*((1+x)/6)) - (12/5+(243/10)*((1+y)/6)) = (81/20)*dx ∧
      (1-x/6) - (1-y/6) = -dx/6 := by
  have ratio : (S-T)/(P-U) = x-y := by
    apply (div_eq_iff (sub_ne_zero.mpr r)).2
    rw [hx,hy]
    ring
  dsimp
  rw [ratio]
  constructor <;> ring

assert_no_sorry observed_interpolation
assert_no_sorry recover_agreement
assert_no_sorry held_prediction
assert_no_sorry sixth_order_identification
assert_no_sorry count_interval
assert_no_sorry predict_other_readings

/-- The 12 admitted rows projected onto (shared load, private load, sign
agreement). Repeated entries have distinct birth signs. The two guard
loads and the signs are columns of agreed_records/receipt.json. -/
def census : List (Fin 3 × Fin 3 × Bool) :=
  [(0,0,true), (0,1,true), (1,0,true), (1,1,true),
   (1,0,false), (1,1,false), (1,1,false), (1,2,false),
   (1,1,true), (1,2,true), (2,1,true), (2,2,true)]

/-- Every observed guard pair with a shared single admits each sign
relation. Every admitted opening with an extreme shared guard agrees. -/
theorem census_fibres :
    (∀ p : Fin 3, (1,p,true) ∈ census ∧ (1,p,false) ∈ census) ∧
    (∀ s p : Fin 3, ∀ b : Bool, (s,p,b) ∈ census → s ≠ 1 → b = true) := by
  decide

/-- For a fixed distribution of guard pairs, their forced agreement mass
is the mass on shared extremes. In a shared-single bin any fraction can
be assigned to its agreeing completions. This characterizes the sharp
agreement interval when the conditional opening weights are free. -/
theorem agreement_range {ι : Type*} [Fintype ι] (mass forced : ι → ℝ)
    (hbound : ∀ i, forced i ≤ mass i) (hnorm : ∑ i, mass i = 1) (x : ℝ) :
    (∃ a : ι → ℝ, (∀ i, forced i ≤ a i ∧ a i ≤ mass i) ∧ ∑ i, a i = x) ↔
      ∑ i, forced i ≤ x ∧ x ≤ 1 := by
  constructor
  · rintro ⟨a, ha, rfl⟩
    exact ⟨Finset.sum_le_sum (fun i _ => (ha i).1),
      hnorm ▸ Finset.sum_le_sum (fun i _ => (ha i).2)⟩
  · rintro ⟨lo,hi⟩
    let e := ∑ i, forced i
    have he : e ≤ 1 := lo.trans hi
    by_cases h : e = 1
    · refine ⟨forced, fun i => ⟨le_rfl, hbound i⟩, ?_⟩
      change e = x
      linarith
    have pos : 0 < 1-e := sub_pos.mpr (lt_of_le_of_ne he h)
    let t := (x-e)/(1-e)
    have t0 : 0 ≤ t := div_nonneg (sub_nonneg.mpr lo) pos.le
    have t1 : t ≤ 1 := (div_le_one pos).2 (by linarith)
    refine ⟨fun i => forced i + t * (mass i-forced i), fun i => ?_, ?_⟩
    · have hgap := sub_nonneg.mpr (hbound i)
      constructor
      · exact le_add_of_nonneg_right (mul_nonneg t0 hgap)
      · linarith [mul_le_mul_of_nonneg_right t1 hgap]
    · rw [Finset.sum_add_distrib, ← Finset.mul_sum, Finset.sum_sub_distrib, hnorm]
      change e + t * (1-e) = x
      dsimp [t]
      rw [div_mul_cancel₀ _ pos.ne']
      ring

/-- Joint guard marginal fixed, birth law free. An admissible split assigns
nonnegative mass to agreeing and opposing words in a bin and zero mass to
either outcome when the native census contains no such opening. Every point
in the interval therefore has a realization on actual signed openings. -/
theorem native_range (m : Fin 3 × Fin 3 → ℝ) (hm : ∀ i, 0 ≤ m i)
    (hn : ∑ i, m i = 1)
    (support : ∀ i, (i.1,i.2,true) ∉ census → m i = 0) (x : ℝ) :
    (∃ a : Fin 3 × Fin 3 → ℝ, (∀ i, 0 ≤ a i ∧ a i ≤ m i ∧
      ((i.1,i.2,true) ∉ census → a i = 0) ∧
      ((i.1,i.2,false) ∉ census → m i - a i = 0)) ∧ ∑ i, a i = x) ↔
      (∑ i, if i.1 = 1 then 0 else m i) ≤ x ∧ x ≤ 1 := by
  let forced (i : Fin 3 × Fin 3) : ℝ := if i.1 = 1 then 0 else m i
  have hf (i) : forced i ≤ m i := by
    by_cases h : i.1 = 1 <;> simp [forced,h,hm i]
  change _ ↔ (∑ i, forced i) ≤ x ∧ x ≤ 1
  rw [← agreement_range m forced hf hn x]
  constructor
  · rintro ⟨a, ha, hx⟩
    refine ⟨a, fun i => ⟨?_, (ha i).2.1⟩, hx⟩
    by_cases h : i.1 = 1
    · simpa [forced,h] using (ha i).1
    · have hno : (i.1,i.2,false) ∉ census := fun member =>
        Bool.noConfusion (census_fibres.2 _ _ _ member h)
      simp [forced,h]
      linarith [(ha i).2.2.2 hno]
  · rintro ⟨a, ha, hx⟩
    refine ⟨a, fun i => ?_, hx⟩
    have nonneg : 0 ≤ a i := calc
      0 ≤ forced i := by by_cases h : i.1 = 1 <;> simp [forced,h,hm i]
      _ ≤ a i := (ha i).1
    refine ⟨nonneg,(ha i).2,fun absent => le_antisymm ((support i absent) ▸ (ha i).2) nonneg,?_⟩
    intro absent
    have h : i.1 ≠ 1 := by
      intro eqn
      exact absent (eqn ▸ (census_fibres.1 i.2).2)
    apply sub_eq_zero.mpr
    exact le_antisymm (by simpa [forced,h] using (ha i).1) (ha i).2

/-- On openings 020121, 022101, 200121 and 202101 both guards read
single. Their 25 pairs of fine colours have the same ordinary conditional
weights on all four words. An arbitrary joint response on those pairs has
one common expected value k at each fixed outcome, including no report.
Fair individual birth signs permit arbitrary sign agreement on this family. -/
theorem fair_sign_blindness (x k : ℝ) :
    x/2 + (1-x)/2 = 1/2 ∧
    x/2 + x/2 = x ∧
    x/2*k + (1-x)/2*k + (1-x)/2*k + x/2*k = k := by
  constructor
  · ring
  constructor <;> ring

/-- Any decoder of the common material record law incurs at least half
the unit agreement range as worst-case absolute error on the four words. -/
theorem blind_error_floor (answer err : ℝ) (opposite : |answer| ≤ err)
    (equal : |answer-1| ≤ err) : 1/2 ≤ err := by
  linarith [(abs_le.mp opposite).2, (abs_le.mp equal).1]

assert_no_sorry census_fibres
assert_no_sorry agreement_range
assert_no_sorry native_range
assert_no_sorry fair_sign_blindness
assert_no_sorry blind_error_floor

end
end OPH.ReciprocalSeam.GuardReconstruction
