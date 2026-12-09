import ObserverPatchHolography.EinsteinBranch.RayPairBalance
import Mathlib.Data.Real.Sqrt
import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Util.AssertNoSorry

/-!
# Response of an aligned null beam in two observer frames

For the same beam event, both the null stress and the measured normal tidal
bilinear form on the time--beam plane are assumed aligned with (dt-dx)².
Their rest-frame coefficients can initially be entirely independent. A further
hypothesis says that a *single function of measured energy alone* accounts for
the tidal readings in the named observers' frames and across preparations.
The results below classify that function on the domain on which it is used.
-/
namespace OPH.EinsteinBranch.NullBeamResponse

open RayPairBalance

/-- A right-moving null bilinear form has covariant entries (s,-s,s).
This is the Einstein tower's time--space contraction, evaluated on a unit
observer velocity when t²-x²=1 and t>0. -/
theorem aligned_read (s t x : ℝ) :
    contraction s (-s) s t x = s * (t-x)^2 := by
  unfold contraction
  ring

/-- A rest read and two opposite moving reads characterize alignment on the
time--beam plane, provided the fixed normal's reader is a symmetric bilinear
form there. These observers have Lorentz speeds ±3/5 and Doppler factors
1/2 and 2. No unmeasured off-plane components are determined. -/
theorem alignment_from_opposite_reads {a j p : ℝ}
    (forward : contraction a j p (5/4) (3/4) = a/4)
    (backward : contraction a j p (5/4) (-3/4) = 4*a) :
    ∀ t x : ℝ, contraction a j p t x = a*(t-x)^2 := by
  unfold contraction at forward backward
  have hj : j = -a := by linarith
  have hp : p = a := by linarith
  intro t x
  simpa [hj, hp] using aligned_read a t x

/-- Every positive photon frequency ratio is realized by a future unit
collinear observer. Both the energy and normal tidal change use its square. -/
theorem doppler_observer (d : ℝ) (hd : 0 < d) :
    ∃ t x : ℝ, 0 < t ∧ t^2 - x^2 = 1 ∧ t-x = d := by
  refine ⟨(d+d⁻¹)/2, (d⁻¹-d)/2, by positivity, ?_, by ring⟩
  field_simp [ne_of_gt hd]
  ring

/-- An ordinary beam of fixed stress I₀ and fixed tidal coefficient a₀ is
seen in arbitrary collinear frames. If their readings all obey the *same*
one-argument response F, its value at every positive energy is fixed.
Neither continuity nor field equations enter. To apply it to another
preparation, its own tidal reading must obey that same function. -/
theorem response_from_one_beam {I₀ a₀ : ℝ} (hI₀ : 0 < I₀) (F : ℝ → ℝ)
    (reads : ∀ t x : ℝ, 0 < t → t^2 - x^2 = 1 →
      F (contraction I₀ (-I₀) I₀ t x) = contraction a₀ (-a₀) a₀ t x)
    {I : ℝ} (hI : 0 < I) : F I = (a₀ / I₀) * I := by
  let d := Real.sqrt (I/I₀)
  have hd : 0 < d := Real.sqrt_pos.2 (div_pos hI hI₀)
  have hd2 : d^2 = I/I₀ := Real.sq_sqrt (le_of_lt (div_pos hI hI₀))
  obtain ⟨t,x,ht,hunit,hfreq⟩ := doppler_observer d hd
  have h := reads t x ht hunit
  have hi : I₀*(I/I₀) = I := by field_simp
  rw [aligned_read, aligned_read, hfreq, hd2, hi] at h
  calc
    F I = a₀ * (I/I₀) := h
    _ = (a₀/I₀)*I := by ring

/-- One shared-source Doppler comparison at ratio two suffices for the
fourfold held prediction, provided the held receiver is linked to the same
energy-only response at that one intensity. No other boosts are needed. -/
theorem held_from_one_comparison {F : ℝ → ℝ} {I₀ a₀ held t x : ℝ}
    (freq : t-x = 2)
    (shared : F (contraction I₀ (-I₀) I₀ t x) = contraction a₀ (-a₀) a₀ t x)
    (matched : held = F (4*I₀)) : held = 4*a₀ := by
  rw [aligned_read, aligned_read, freq] at shared
  norm_num at shared
  simpa [mul_comm] using matched.trans (by simpa [mul_comm] using shared)

open Filter Topology

/-- A single Doppler factor two gives fourfold readings. Assume this
identity at *each* intensity in (0,cap], plus a common limiting weak-beam
response per unit energy. Iterating towards zero identifies the response
everywhere on that interval. No analyticity or global set of boosts is used. -/
theorem single_boost_weak_limit {Q : ℝ → ℝ} {cap c : ℝ}
    (scale : ∀ x : ℝ, 0 < x → 4*x ≤ cap → Q (4*x) = 4*Q x)
    (weak : Tendsto (fun x => Q x/x) (𝓝[>] 0) (𝓝 c))
    {I : ℝ} (hI : 0 < I) (hcap : I ≤ cap) : Q I = c * I := by
  let s (n : ℕ) := I*(1/4 : ℝ)^n
  have hs (n : ℕ) : 0 < s n := by dsimp [s]; positivity
  have hsle (n : ℕ) : s n ≤ cap := by
    apply le_trans _ hcap
    simpa [s] using mul_le_mul_of_nonneg_left
      (show (1/4 : ℝ)^n ≤ 1 from pow_le_one₀ (by norm_num) (by norm_num)) hI.le
  have step (n : ℕ) : 4*s (n+1) = s n := by simp [s, pow_succ]; ring
  have orbit (n : ℕ) : Q (s n) / s n = Q I / I := by
    induction n with
    | zero => simp [s]
    | succ n ih =>
      have H := scale _ (hs (n+1)) ((step n).trans_le (hsle n))
      rw [step n] at H
      rw [← ih, H]
      apply (div_eq_div_iff (hs (n+1)).ne' (hs n).ne').mpr
      rw [← step n]
      ring
  have hzero : Tendsto s atTop (𝓝 0) := by
    simpa [s] using (tendsto_pow_atTop_nhds_zero_of_lt_one
      (by norm_num : 0 ≤ (1/4 : ℝ)) (by norm_num)).const_mul I
  have hright : Tendsto s atTop (𝓝[>] 0) :=
    tendsto_nhdsWithin_iff.mpr ⟨hzero, Eventually.of_forall hs⟩
  have fixed : Tendsto (fun _ : ℕ => Q I/I) atTop (𝓝 c) :=
    (weak.comp hright).congr (fun n => orbit n)
  exact (div_eq_iff hI.ne').mp (tendsto_nhds_unique tendsto_const_nhds fixed)

/-- With a second intensity J carried by a local reference, a nonlinear
two-input law can have the correct transformation under *every* boost. -/
noncomputable def withReference (k I J : ℝ) : ℝ := k * I^2 / J

theorem reference_covariance (k I J d : ℝ) (hd : 0 < d) (hJ : 0 < J) :
    withReference k (d^2*I) (d^2*J) = d^2 * withReference k I J := by
  unfold withReference
  field_simp [ne_of_gt hd, ne_of_gt hJ]

/-- Both laws agree on blank and ordinary rest-frame tidal reads. At doubled
field amplitude the energy quadruples; the two tidal predictions separate
at any nonzero ordinary reading. The reference stays fixed in this lab. -/
theorem ordinary_and_held (k J : ℝ) (hk : 0 < k) (hJ : 0 < J) :
    withReference k 0 J = 0 ∧ withReference k J J = k*J ∧
    k*(4*J) = 4*(k*J) ∧ withReference k (4*J) J = 16*(k*J) ∧
    4*(k*J) ≠ 16*(k*J) := by
  have hpos := mul_pos hk hJ
  unfold withReference
  refine ⟨by simp, ?_, by ring, ?_, by linarith⟩
  · field_simp [ne_of_gt hJ]
  · field_simp [ne_of_gt hJ]
    ring

/-- An unbiased matched-copy reader averages the conditional means of two
equiprobable intensities. The mean intensity remains J; the quadratic law
has excess k*δ²/J over the steady J arm, while the linear law cancels.
The application takes 0<δ≤J and k>0, making the excess strictly positive. -/
theorem matched_mean_lottery (k J δ : ℝ) (hJ : 0 < J) :
    ((J-δ)+(J+δ))/2=J ∧
    (k*(J-δ)+k*(J+δ))/2=k*J ∧
    (withReference k (J-δ) J + withReference k (J+δ) J)/2 -
      withReference k J J = k*δ^2/J := by
  unfold withReference
  refine ⟨by ring, by ring, ?_⟩
  field_simp [ne_of_gt hJ]
  ring

assert_no_sorry aligned_read
assert_no_sorry alignment_from_opposite_reads
assert_no_sorry doppler_observer
assert_no_sorry response_from_one_beam
assert_no_sorry held_from_one_comparison
assert_no_sorry single_boost_weak_limit
assert_no_sorry reference_covariance
assert_no_sorry ordinary_and_held
assert_no_sorry matched_mean_lottery
#print axioms aligned_read
#print axioms alignment_from_opposite_reads
#print axioms doppler_observer
#print axioms response_from_one_beam
#print axioms held_from_one_comparison
#print axioms single_boost_weak_limit
#print axioms reference_covariance
#print axioms ordinary_and_held
#print axioms matched_mean_lottery

end OPH.EinsteinBranch.NullBeamResponse
