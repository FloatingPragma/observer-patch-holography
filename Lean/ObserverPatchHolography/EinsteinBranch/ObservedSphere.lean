import Mathlib.Tactic
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.Complex.Trigonometric
import Mathlib.Util.AssertNoSorry

/-!
# Postdictions on the observation-selected sphere

The subdivision level is a supplied carrier datum. The area and horizon
equalities below are premises about the same set of observer records.
-/

namespace OPH.EinsteinBranch.ObservedSphere

/-- Subdivision ordinal selected by the distance and clock comparison. -/
def level : ℕ := 202

/-- One echosahedron per triangle after uniform fourfold subdivision. -/
def cells (l : ℕ) : ℕ := 20 * 4 ^ l

theorem cells_succ (l : ℕ) : cells (l + 1) = 4 * cells l := by
  simp [cells, pow_succ]
  ring

set_option exponentiation.threshold 512 in
theorem observed_cells : cells level = 5 * 2 ^ 406 := by decide

/-- The calibrated screen area determines the de Sitter amplitudes once
the screen has been identified with the observer's horizon. The geometry
uses the horizon area directly. -/
theorem level202_amplitudes_from_horizon_area
    {pixel ell horizonArea curvature lightSpeed vacuumRate : ℝ}
    (curvature_ne : curvature ≠ 0)
    (screen_horizon : horizonArea = cells level * (pixel * ell ^ 2))
    (deSitter_area : horizonArea = 12 * Real.pi / curvature)
    (vacuum_clock : vacuumRate ^ 2 = lightSpeed ^ 2 * curvature / 3) :
    curvature * ell ^ 2 = 12 * Real.pi / (cells level * pixel) ∧
      (vacuumRate * ell) ^ 2 = 4 * Real.pi * lightSpeed ^ 2 / (cells level * pixel) := by
  have hArea := (eq_div_iff curvature_ne).mp (screen_horizon.symm.trans deSitter_area)
  have hProduct : (cells level : ℝ) * pixel * (curvature * ell ^ 2) = 12 * Real.pi := by
    linear_combination hArea
  have hNonzero : (cells level : ℝ) * pixel ≠ 0 := by
    intro hZero
    rw [hZero, zero_mul] at hProduct
    linarith only [hProduct, Real.pi_pos]
  have hCurvature : curvature * ell ^ 2 = 12 * Real.pi / (cells level * pixel) := by
    exact (eq_div_iff hNonzero).mpr (by rw [mul_comm]; exact hProduct)
  refine ⟨hCurvature, ?_⟩
  rw [mul_pow, vacuum_clock]
  calc
    (lightSpeed ^ 2 * curvature / 3) * ell ^ 2 =
        (lightSpeed ^ 2 / 3) * (curvature * ell ^ 2) := by ring
    _ = 4 * Real.pi * lightSpeed ^ 2 / (cells level * pixel) := by
      rw [hCurvature]
      ring

/-- With one calibrated area per cell, the quarter-area rule gives entropy
in nats if that calibrated whole-screen area belongs to one horizon. -/
theorem horizon_entropy {l : ℕ} {pixel ell area entropy : ℝ}
    (nonzero : ell ≠ 0)
    (area_readback : area = cells l * (pixel * ell ^ 2))
    (entropy_readback : entropy = area / (4 * ell ^ 2)) :
    entropy = cells l * pixel / 4 := by
  rw [entropy_readback, area_readback]
  field_simp

/-- The same entropy, expressed by a de Sitter horizon and by the
calibrated carrier, determines the dimensionless vacuum amplitude. -/
theorem vacuum_amplitude {ell area entropy curvature : ℝ}
    (ell_ne : ell ≠ 0) (curvature_ne : curvature ≠ 0)
    (entropy_readback : entropy = area / (4 * ell ^ 2))
    (horizon_area : area = 12 * Real.pi / curvature) :
    curvature * ell ^ 2 = 3 * Real.pi / entropy := by
  have h : entropy * (curvature * ell ^ 2) = 3 * Real.pi := by
    rw [entropy_readback, horizon_area]
    field_simp
    ring
  have entropy_ne : entropy ≠ 0 := by
    intro hz
    rw [hz, zero_mul] at h
    linarith [Real.pi_pos]
  exact (eq_div_iff entropy_ne).2 (by simpa [mul_comm] using h)

/-- Once the measured area and public-record entropy are the horizon
readings of this carrier, the vacuum amplitude follows from the census. -/
theorem calibrated_level202_amplitude {pixel ell area entropy curvature : ℝ}
    (ell_ne : ell ≠ 0) (curvature_ne : curvature ≠ 0)
    (area_readback : area = cells level * (pixel * ell ^ 2))
    (entropy_readback : entropy = area / (4 * ell ^ 2))
    (horizon_area : area = 12 * Real.pi / curvature) :
    curvature * ell ^ 2 = 3 * Real.pi / (cells level * pixel / 4) := by
  rw [← horizon_entropy ell_ne area_readback entropy_readback]
  exact vacuum_amplitude ell_ne curvature_ne entropy_readback horizon_area

/-- An independently ranged round shell and its static clock lapse determine
the area of the horizon of the same de Sitter static patch. The time
coordinate is normalized by the central observer's proper time. -/
theorem static_shell_area_readback {r radius lapse : ℝ}
    (hradius : 0 < radius)
    (hlapse : lapse ^ 2 = 1 - r ^ 2 / radius ^ 2) :
    4 * Real.pi * r ^ 2 = (4 * Real.pi * radius ^ 2) * (1 - lapse ^ 2) := by
  rw [hlapse]
  field_simp
  ring

/-- A positive deficit in the squared clock ratio allows the area readback
to be inverted. The equation relates a shell area and a lapse measured
on the same shell. -/
theorem horizon_area_from_shell {shellArea horizonArea lapse : ℝ}
    (hdeficit : 0 < 1 - lapse ^ 2)
    (readback : shellArea = horizonArea * (1 - lapse ^ 2)) :
    horizonArea = shellArea / (1 - lapse ^ 2) := by
  exact (eq_div_iff (ne_of_gt hdeficit)).mpr readback.symm

/-- A calibrated round screen can be an interior shell of any larger
de Sitter static horizon, with its associated clock lapse. -/
theorem fixed_screen_allows_larger_horizon {screenArea horizonArea : ℝ}
    (hScreen : 0 < screenArea) (hLarger : screenArea < horizonArea) :
    ∃ lapse : ℝ, 0 < lapse ∧ lapse < 1 ∧
      screenArea = horizonArea * (1 - lapse ^ 2) := by
  have hHorizon := hScreen.trans hLarger
  have hRatio := div_pos hScreen hHorizon
  have hBelow : screenArea / horizonArea < 1 := (div_lt_iff₀ hHorizon).mpr (by simpa using hLarger)
  let lapse := Real.sqrt (1 - screenArea / horizonArea)
  have hSquare : lapse ^ 2 = 1 - screenArea / horizonArea :=
    Real.sq_sqrt (by linarith)
  refine ⟨lapse, Real.sqrt_pos.2 (by linarith), ?_, ?_⟩
  · nlinarith [sq_nonneg (lapse - 1), Real.sqrt_nonneg (1 - screenArea / horizonArea)]
  · rw [hSquare]
    field_simp
    ring

/-- On the spatially flat expanding vacuum de Sitter branch an ingoing
null front has proper areal-radius drift `H * R - c`. Tangency of that
front to the calibrated screen identifies its radius with `c / H`. -/
theorem horizon_radius_from_ingoing_tangency {radius vacuumRate lightSpeed drift : ℝ}
    (hRate : 0 < vacuumRate)
    (ingoing_readback : drift = vacuumRate * radius - lightSpeed)
    (tangent : drift = 0) :
    radius = lightSpeed / vacuumRate := by
  apply (eq_div_iff hRate.ne').mpr
  linarith [ingoing_readback, tangent]

/-- A measured bound on ingoing areal drift at a calibrated radius gives
the vacuum-rate interval, including finite resolution around zero. -/
theorem vacuum_rate_enclosure_from_ingoing_drift {radius vacuumRate lightSpeed drift ε : ℝ}
    (hRadius : 0 < radius)
    (ingoing_readback : drift = vacuumRate * radius - lightSpeed)
    (bounded : |drift| ≤ ε) :
    (lightSpeed - ε) / radius ≤ vacuumRate ∧ vacuumRate ≤ (lightSpeed + ε) / radius := by
  obtain ⟨hLo, hHi⟩ := abs_le.mp bounded
  exact ⟨(div_le_iff₀ hRadius).mpr (by linarith), (le_div_iff₀ hRadius).mpr (by linarith)⟩

/-- Equal calibrated radii on the same ingoing front at two distinct
times suffice on the expanding de Sitter branch. The readback is the
integrated radial null law rather than an estimate of a derivative. -/
theorem horizon_radius_from_two_null_radii {initial final vacuumRate lightSpeed elapsed : ℝ}
    (hRate : 0 < vacuumRate) (hElapsed : 0 < elapsed)
    (readback : final - initial =
      (initial - lightSpeed / vacuumRate) * (Real.exp (vacuumRate * elapsed) - 1))
    (unchanged : final = initial) :
    initial = lightSpeed / vacuumRate := by
  have hFactor : 0 < Real.exp (vacuumRate * elapsed) - 1 := by
    exact sub_pos.mpr (Real.one_lt_exp_iff.mpr (mul_pos hRate hElapsed))
  rw [unchanged, sub_self] at readback
  exact sub_eq_zero.mp ((mul_eq_zero.mp readback.symm).resolve_right hFactor.ne')

/-- A finite displacement reading bounds the error in the vacuum rate inferred
from the initial radius. The duration is a lower bound on the elapsed proper
time, and the displacement bound includes the two readings' uncertainties. -/
theorem vacuum_rate_error_from_two_null_radii
    {initial final vacuumRate lightSpeed elapsed timeLower error : ℝ}
    (hInitial : 0 < initial) (hRate : 0 < vacuumRate)
    (hTime : 0 < timeLower) (hElapsed : timeLower ≤ elapsed)
    (readback : final - initial =
      (initial - lightSpeed / vacuumRate) * (Real.exp (vacuumRate * elapsed) - 1))
    (bounded : |final - initial| ≤ error) :
    |vacuumRate - lightSpeed / initial| ≤ error / (initial * timeLower) := by
  have hFactor : vacuumRate * timeLower ≤ Real.exp (vacuumRate * elapsed) - 1 := by
    have hProduct := mul_le_mul_of_nonneg_left hElapsed hRate.le
    linarith [Real.add_one_le_exp (vacuumRate * elapsed)]
  rw [readback, abs_mul, abs_of_nonneg ((mul_pos hRate hTime).le.trans hFactor)] at bounded
  have hBound := (mul_le_mul_of_nonneg_left hFactor (abs_nonneg _)).trans bounded
  apply (le_div_iff₀ (mul_pos hInitial hTime)).mpr
  have hRead : (vacuumRate - lightSpeed / initial) * initial =
      (initial - lightSpeed / vacuumRate) * vacuumRate := by
    field_simp [hInitial.ne', hRate.ne']
  have hAbs : |vacuumRate - lightSpeed / initial| * initial =
      |initial - lightSpeed / vacuumRate| * vacuumRate := by
    simpa only [abs_mul, abs_of_pos hInitial, abs_of_pos hRate] using congrArg abs hRead
  calc
    |vacuumRate - lightSpeed / initial| * (initial * timeLower) =
        |initial - lightSpeed / vacuumRate| * (vacuumRate * timeLower) := by
      rw [← mul_assoc, hAbs, mul_assoc]
    _ ≤ error := hBound

/-- The same angular pencil on two round sections calibrates areal displacement
from proper area. A positive lower bound on the summed radii keeps the inverse
well-conditioned. The area error is a bound on the true area difference. -/
theorem null_radius_displacement_from_pencil_areas
    {solidAngle initial final firstArea secondArea radiusSumLower areaError : ℝ}
    (hAngle : 0 < solidAngle) (hLower : 0 < radiusSumLower)
    (hSum : radiusSumLower ≤ initial + final)
    (first : firstArea = solidAngle * initial ^ 2)
    (second : secondArea = solidAngle * final ^ 2)
    (bounded : |secondArea - firstArea| ≤ areaError) :
    |final - initial| ≤ areaError / (solidAngle * radiusSumLower) := by
  have hDifference : secondArea - firstArea =
      (final - initial) * (solidAngle * (initial + final)) := by
    rw [first, second]
    ring
  rw [hDifference, abs_mul, abs_of_pos (mul_pos hAngle (hLower.trans_le hSum))] at bounded
  exact (le_div_iff₀ (mul_pos hAngle hLower)).mpr
    ((mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hSum hAngle.le)
      (abs_nonneg (final - initial))).trans bounded)

/-- A positive round-shell area measured with unit lapse excludes a finite
de Sitter horizon for this static-patch readback. -/
theorem unit_lapse_excludes_finite_horizon {shellArea horizonArea : ℝ}
    (hArea : 0 < shellArea) (readback : shellArea = horizonArea * (1 - (1 : ℝ) ^ 2)) :
    False := by
  simp at readback
  exact hArea.ne' readback

/-- Separate bounds on the measured shell area and lapse enclose the
horizon area. The upper lapse endpoint must stay below one. -/
theorem horizon_area_enclosure {shellArea horizonArea lapse aLo aHi zLo zHi : ℝ}
    (ha : 0 ≤ aLo) (hz : 0 ≤ zLo) (hBelow : zHi < 1)
    (hAreaLo : aLo ≤ shellArea) (hAreaHi : shellArea ≤ aHi)
    (hLapseLo : zLo ≤ lapse) (hLapseHi : lapse ≤ zHi)
    (readback : shellArea = horizonArea * (1 - lapse ^ 2)) :
    aLo / (1 - zLo ^ 2) ≤ horizonArea ∧ horizonArea ≤ aHi / (1 - zHi ^ 2) := by
  have hLapseNonneg := le_trans hz hLapseLo
  have hLowPos : 0 < 1 - zHi ^ 2 := by
    have hzHiNonneg := le_trans hLapseNonneg hLapseHi
    nlinarith [mul_pos (sub_pos.mpr hBelow) (show 0 < 1 + zHi by linarith)]
  have hSqLo : zLo ^ 2 ≤ lapse ^ 2 := by gcongr
  have hSqHi : lapse ^ 2 ≤ zHi ^ 2 := by gcongr
  have hDeficitPos : 0 < 1 - lapse ^ 2 := by linarith
  have hHighPos : 0 < 1 - zLo ^ 2 := by linarith
  have hNonneg : 0 ≤ horizonArea := by
    rw [horizon_area_from_shell hDeficitPos readback]
    exact div_nonneg (le_trans ha hAreaLo) (le_of_lt hDeficitPos)
  constructor
  · apply (div_le_iff₀ hHighPos).mpr
    calc
      aLo ≤ shellArea := hAreaLo
      _ = horizonArea * (1 - lapse ^ 2) := readback
      _ ≤ horizonArea * (1 - zLo ^ 2) := mul_le_mul_of_nonneg_left (by linarith) hNonneg
  · apply (le_div_iff₀ hLowPos).mpr
    calc
      horizonArea * (1 - zHi ^ 2) ≤ horizonArea * (1 - lapse ^ 2) :=
        mul_le_mul_of_nonneg_left (by linarith) hNonneg
      _ = shellArea := readback.symm
      _ ≤ aHi := hAreaHi

/-- A measured shell tests the proposed quarter-area assignment without
using the target cosmological constant. A code of size `messages` has
entropy `log messages` in nats. -/
theorem horizon_code_area_test {shellArea horizonArea lapse ell : ℝ} {messages : ℕ}
    (hell : ell ≠ 0)
    (readback : shellArea = horizonArea * (1 - lapse ^ 2))
    (attachment : Real.log (messages : ℝ) = horizonArea / (4 * ell ^ 2)) :
    shellArea = (4 * ell ^ 2 * Real.log (messages : ℝ)) * (1 - lapse ^ 2) := by
  rw [attachment]
  field_simp
  exact readback

/-- On the static de Sitter branch the normalized half-duration of a
central diamond is `cT/(2R)`. Two diamonds of durations `T` and `2T`
relate their proper waist areas to the same limiting horizon area. -/
theorem deSitter_diamond_double_duration {horizonArea firstArea secondArea halfTime : ℝ}
    (hHorizon : 0 < horizonArea)
    (first : firstArea = horizonArea * Real.tanh halfTime ^ 2)
    (second : secondArea = horizonArea * Real.tanh (2 * halfTime) ^ 2) :
    secondArea * (1 + firstArea / horizonArea) ^ 2 = 4 * firstArea := by
  have hDouble : Real.tanh (2 * halfTime) =
      2 * Real.tanh halfTime / (1 + Real.tanh halfTime ^ 2) := by
    simp only [Real.tanh_eq_sinh_div_cosh, Real.sinh_two_mul, Real.cosh_two_mul]
    have hCosh := (Real.cosh_pos halfTime).ne'
    have hSum : Real.cosh halfTime ^ 2 + Real.sinh halfTime ^ 2 ≠ 0 := by positivity
    field_simp [hCosh, hSum]
  have hFraction : firstArea / horizonArea = Real.tanh halfTime ^ 2 := by
    rw [first]
    field_simp
  rw [hFraction, first, second, hDouble]
  have hDen : 1 + Real.tanh halfTime ^ 2 ≠ 0 := by positivity
  field_simp [hDen]
  ring

/-- Recover a positive horizon area from measured waist areas with
durations in the ratio one to two on the same central clock. -/
theorem horizon_area_from_diamond_pair {horizonArea firstArea secondArea : ℝ}
    (hHorizon : 0 < horizonArea) (hFirst : 0 < firstArea) (hSecond : 0 < secondArea)
    (relation : secondArea * (1 + firstArea / horizonArea) ^ 2 = 4 * firstArea) :
    horizonArea = firstArea / (2 * Real.sqrt (firstArea / secondArea) - 1) := by
  have hSquared : ((1 + firstArea / horizonArea) / 2) ^ 2 = firstArea / secondArea := by
    apply (eq_div_iff hSecond.ne').mpr
    calc
      ((1 + firstArea / horizonArea) / 2) ^ 2 * secondArea =
          (secondArea * (1 + firstArea / horizonArea) ^ 2) / 4 := by ring
      _ = firstArea := by rw [relation]; ring
  have hSqrt : Real.sqrt (firstArea / secondArea) = (1 + firstArea / horizonArea) / 2 := by
    rw [← hSquared, Real.sqrt_sq (by positivity)]
  have hDen : 2 * Real.sqrt (firstArea / secondArea) - 1 = firstArea / horizonArea := by
    rw [hSqrt]
    ring
  rw [hDen]
  exact (eq_div_iff (div_pos hFirst hHorizon).ne').mpr (by field_simp)

/-- A decoded code and the first properly ranged waist predict a held
second waist. The capacity assignment must refer to the same horizon. -/
theorem diamond_second_waist_from_code {horizonArea firstArea secondArea ell : ℝ}
    {messages : ℕ} (hHorizon : 0 < horizonArea) (hFirst : 0 ≤ firstArea)
    (attachment : horizonArea = 4 * ell ^ 2 * Real.log (messages : ℝ))
    (relation : secondArea * (1 + firstArea / horizonArea) ^ 2 = 4 * firstArea) :
    secondArea = 4 * firstArea / (1 + firstArea / (4 * ell ^ 2 * Real.log (messages : ℝ))) ^ 2 := by
  rw [← attachment]
  have hDen : (1 + firstArea / horizonArea) ^ 2 ≠ 0 := by positivity
  exact (eq_div_iff hDen).mpr relation

/-- The second waist divided by four times the first differs from the
flat-space ratio by at most twice the first waist fraction of the horizon. -/
theorem diamond_ratio_deficit_bound {ratio fraction : ℝ}
    (hFraction : 0 ≤ fraction) (relation : ratio * (1 + fraction) ^ 2 = 1) :
    0 ≤ 1 - ratio ∧ 1 - ratio ≤ 2 * fraction := by
  have hDen : 0 < (1 + fraction) ^ 2 := by positivity
  have hDeficit : 1 - ratio = fraction * (2 + fraction) / (1 + fraction) ^ 2 := by
    apply (eq_div_iff hDen.ne').mpr
    calc
      (1 - ratio) * (1 + fraction) ^ 2 =
          (1 + fraction) ^ 2 - ratio * (1 + fraction) ^ 2 := by ring
      _ = fraction * (2 + fraction) := by rw [relation]; ring
  rw [hDeficit]
  refine ⟨by positivity, (div_le_iff₀ hDen).mpr ?_⟩
  have hRemainder : 0 ≤ fraction ^ 2 * (3 + 2 * fraction) := by positivity
  nlinarith only [hRemainder]

/-- A finite central diamond lies within the horizon area, with an
explicit exponential remainder under the static de Sitter waist law. -/
theorem deSitter_diamond_area_gap {horizonArea waistArea halfTime : ℝ}
    (hHorizon : 0 ≤ horizonArea)
    (readback : waistArea = horizonArea * Real.tanh halfTime ^ 2) :
    0 ≤ horizonArea - waistArea ∧
      horizonArea - waistArea ≤ 4 * horizonArea * Real.exp (-(2 * halfTime)) := by
  have hCosh := Real.cosh_pos halfTime
  have hIdentity : 1 - Real.tanh halfTime ^ 2 = 1 / Real.cosh halfTime ^ 2 := by
    rw [Real.tanh_eq_sinh_div_cosh, div_pow]
    field_simp
    exact Real.cosh_sq_sub_sinh_sq halfTime
  have hGap : horizonArea - waistArea = horizonArea / Real.cosh halfTime ^ 2 := by
    rw [readback, ← mul_one_sub, hIdentity, mul_one_div]
  have hBound : Real.exp halfTime / 2 ≤ Real.cosh halfTime := by
    rw [Real.cosh_eq]
    linarith [Real.exp_pos (-halfTime)]
  rw [hGap]
  refine ⟨by positivity, ?_⟩
  calc
    horizonArea / Real.cosh halfTime ^ 2 ≤ horizonArea / (Real.exp halfTime / 2) ^ 2 := by
      have hExp := Real.exp_pos halfTime
      gcongr
    _ = 4 * horizonArea * Real.exp (-(2 * halfTime)) := by
      rw [Real.exp_neg, two_mul, Real.exp_add]
      field_simp
      ring

/-- An injective encoding distinguishes at most as many inputs as there are
fixed-width readouts. For a noisy channel the same bound applies if the
message supports are nonempty and pairwise disjoint. One representative
readout per support then gives the injection. -/
theorem bit_record_code_bound {Message : Type*} [Fintype Message]
    {bits : ℕ} (encode : Message → Fin bits → Bool) (h : Function.Injective encode) :
    Fintype.card Message ≤ 2 ^ bits := by
  simpa using Fintype.card_le_of_injective encode h

/-- The nats available through a fixed-width tape bound any zero-error
assignment of its record alphabet to a horizon. -/
theorem bit_record_entropy_bound {Message : Type*} [Fintype Message] [Nonempty Message]
    {bits : ℕ} (encode : Message → Fin bits → Bool) (h : Function.Injective encode) :
    Real.log (Fintype.card Message : ℝ) ≤ (bits : ℝ) * Real.log 2 := by
  calc
    Real.log (Fintype.card Message : ℝ) ≤ Real.log ((2 : ℝ) ^ bits) := by
      apply Real.log_le_log
      · exact_mod_cast Fintype.card_pos
      · exact_mod_cast bit_record_code_bound encode h
    _ = (bits : ℝ) * Real.log 2 := Real.log_pow ..

/-- The fixed center export records one twelve-bit sector word, thirty-three
eight-shot banks and two twelve-bit detector words per sweep. -/
def centerRecordBits (sweeps : ℕ) : ℕ := 12 + sweeps * (33 * 8 + 2 * 12)

theorem center_record_bits_1000 : centerRecordBits 1000 = 288012 := by decide

/-- With the separately calibrated matter-to-vacuum ratio at the observer's
present epoch, the flat dust-plus-vacuum clock gives a present rate. -/
theorem present_clock_rate {vacuum ratio measured : ℝ}
    (ratio_nonneg : 0 ≤ ratio)
    (clock_readback : measured = vacuum * Real.sqrt (1 + ratio)) :
    measured ^ 2 = vacuum ^ 2 * (1 + ratio) := by
  rw [clock_readback, mul_pow, Real.sq_sqrt (by linarith)]

/-- Adjacent level rates bracket the interval for the declared calibrated
vacuum-rate family; strict antitonicity excludes all other levels. -/
theorem interval_identifies_level (rate : ℕ → ℝ) (decreasing : StrictAnti rate)
    (lo hi : ℝ) (left : hi < rate (level - 1)) (right : rate (level + 1) < lo)
    (center : lo ≤ rate level ∧ rate level ≤ hi) (k : ℕ) :
    (lo ≤ rate k ∧ rate k ≤ hi) ↔ k = level := by
  constructor
  · intro hk
    by_contra different
    have adjacent : k ≤ level - 1 ∨ level + 1 ≤ k := by
      unfold level at *
      omega
    rcases adjacent with below | above
    · exact (not_lt_of_ge (decreasing.antitone below)) (lt_of_le_of_lt hk.2 left)
    · exact (not_lt_of_ge (decreasing.antitone above)) (lt_of_lt_of_le right hk.1)
  · rintro rfl
    exact center

assert_no_sorry observed_cells
assert_no_sorry level202_amplitudes_from_horizon_area
assert_no_sorry horizon_entropy
assert_no_sorry vacuum_amplitude
assert_no_sorry calibrated_level202_amplitude
assert_no_sorry static_shell_area_readback
assert_no_sorry horizon_area_from_shell
assert_no_sorry fixed_screen_allows_larger_horizon
assert_no_sorry horizon_radius_from_ingoing_tangency
assert_no_sorry vacuum_rate_enclosure_from_ingoing_drift
assert_no_sorry horizon_radius_from_two_null_radii
assert_no_sorry vacuum_rate_error_from_two_null_radii
assert_no_sorry null_radius_displacement_from_pencil_areas
assert_no_sorry unit_lapse_excludes_finite_horizon
assert_no_sorry horizon_area_enclosure
assert_no_sorry horizon_code_area_test
assert_no_sorry deSitter_diamond_double_duration
assert_no_sorry horizon_area_from_diamond_pair
assert_no_sorry diamond_second_waist_from_code
assert_no_sorry diamond_ratio_deficit_bound
assert_no_sorry deSitter_diamond_area_gap
assert_no_sorry bit_record_code_bound
assert_no_sorry bit_record_entropy_bound
assert_no_sorry center_record_bits_1000
assert_no_sorry present_clock_rate
assert_no_sorry interval_identifies_level

end OPH.EinsteinBranch.ObservedSphere
