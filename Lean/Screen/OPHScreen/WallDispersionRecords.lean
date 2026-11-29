import Mathlib.Data.Real.Basic
import Mathlib.Tactic

namespace OPH.WallDispersion

/-- Count intervals after squaring positive spatial and temporal readings. -/
structure RecordBox where
  waveLow : ℝ
  waveHigh : ℝ
  frequencyLow : ℝ
  frequencyHigh : ℝ

/-- The same gap and speed fit both readings inside their allowed intervals. -/
def RecordBox.Fits (r : RecordBox) (gapSquared speedSquared : ℝ) : Prop :=
  ∃ k frequency, r.waveLow ≤ k ∧ k ≤ r.waveHigh ∧
    r.frequencyLow ≤ frequency ∧ frequency ≤ r.frequencyHigh ∧
    frequency = gapSquared + speedSquared * k

/-- Two count boxes bound the difference of squared frequencies at the one common speed. -/
theorem RecordBox.secants {a b : RecordBox} {gap speed : ℝ} (speed_nonneg : 0 ≤ speed)
    (ha : a.Fits gap speed) (hb : b.Fits gap speed) :
    b.frequencyLow - a.frequencyHigh ≤ speed * (b.waveHigh - a.waveLow) ∧
      speed * (b.waveLow - a.waveHigh) ≤ b.frequencyHigh - a.frequencyLow := by
  obtain ⟨ka, wa, ka_low, ka_high, wa_low, wa_high, ha⟩ := ha
  obtain ⟨kb, wb, kb_low, kb_high, wb_low, wb_high, hb⟩ := hb
  have diff : wb - wa = speed * (kb - ka) := by rw [ha, hb]; ring
  constructor
  · calc
      b.frequencyLow - a.frequencyHigh ≤ wb - wa := sub_le_sub wb_low wa_high
      _ = speed * (kb - ka) := diff
      _ ≤ speed * (b.waveHigh - a.waveLow) :=
        mul_le_mul_of_nonneg_left (sub_le_sub kb_high ka_low) speed_nonneg
  · calc
      speed * (b.waveLow - a.waveHigh) ≤ speed * (kb - ka) :=
        mul_le_mul_of_nonneg_left (sub_le_sub kb_low ka_high) speed_nonneg
      _ = wb - wa := diff.symm
      _ ≤ b.frequencyHigh - a.frequencyLow := sub_le_sub wb_high wa_low

/-- The smallest resolved line on each released guide, using the outward
squared intervals in the replay receipt. -/
def prefix8 : RecordBox := ⟨0.0986948977, 0.0987355751, 995.8838948372, 995.8848976675⟩
def prefix6 : RecordBox := ⟨0.1542244911, 0.1542611095, 997.6209778510, 997.6219492930⟩
def prefix4 : RecordBox := ⟨0.2741933326, 0.2742250804, 1001.3032386017, 1001.3041711164⟩

def eightSecond : RecordBox := ⟨0.3948199108, 0.3948650908, 1005.0328648634, 1005.0338309356⟩
def eightThird : RecordBox := ⟨0.8883228223, 0.8883738057, 1019.3109794421, 1019.3120115363⟩

/-- The three native prefixes exclude one exact gap and speed with no length correction. -/
theorem no_common_prefix_dispersion {gap speed : ℝ} (speed_nonneg : 0 ≤ speed)
    (ha : prefix8.Fits gap speed) (hb : prefix6.Fits gap speed)
    (hc : prefix4.Fits gap speed) : False := by
  have lower := (RecordBox.secants speed_nonneg ha hb).1
  have upper := (RecordBox.secants speed_nonneg hb hc).2
  norm_num [prefix8, prefix6, prefix4] at lower upper
  linarith

/-- The three smallest lines on the eight-dimer guide also have incompatible slopes. -/
theorem no_exact_eight_dimer_dispersion {gap speed : ℝ} (speed_nonneg : 0 ≤ speed)
    (ha : prefix8.Fits gap speed) (hb : eightSecond.Fits gap speed)
    (hc : eightThird.Fits gap speed) : False := by
  have lower := (RecordBox.secants speed_nonneg ha hb).1
  have upper := (RecordBox.secants speed_nonneg hb hc).2
  norm_num [prefix8, eightSecond, eightThird] at lower upper
  linarith

/-- Completing the complementary-region quadratic form gives the line shift
used by the full native frame certificate. -/
theorem schur_quad_upper {a b c τ x y : ℝ} (gap : c < τ) :
    a * x ^ 2 + 2 * b * x * y + c * y ^ 2 ≤
      (a + b ^ 2 / (τ - c)) * x ^ 2 + τ * y ^ 2 := by
  have hpos : 0 < τ - c := sub_pos.mpr gap
  have h := mul_nonneg hpos.le (sq_nonneg (y - b * x / (τ - c)))
  have h_eq :
      (τ - c) * (y - b * x / (τ - c)) ^ 2 =
        (a + b ^ 2 / (τ - c)) * x ^ 2 + τ * y ^ 2 -
          (a * x ^ 2 + 2 * b * x * y + c * y ^ 2) := by
    field_simp [ne_of_gt hpos]
    ring
  rw [h_eq] at h
  linarith

/-- A sampled frequency with source error e inherits the finite squared
dispersion bound once the calibrated bulk cosine has its quartic remainder. -/
theorem squared_bulk_error {m a b q ω Ω e : ℝ}
    (hm : 0 ≤ m) (ha : 0 ≤ a) (hq : 0 ≤ q) (he : 0 ≤ e)
    (hpositive : 0 ≤ Ω - m) (hquadratic : Ω - m ≤ a * q ^ 2)
    (hquartic : a * q ^ 2 - (Ω - m) ≤ b * q ^ 4)
    (hsource : |ω - Ω| ≤ e) :
    |ω ^ 2 - (m ^ 2 + 2 * m * a * q ^ 2)| ≤
      max (2 * m * b) (a ^ 2) * q ^ 4 + e * (2 * (m + a * q ^ 2) + e) := by
  have hu : 0 ≤ a * q ^ 2 := mul_nonneg ha (sq_nonneg q)
  have hrem : 0 ≤ a * q ^ 2 - (Ω - m) := sub_nonneg.mpr hquadratic
  have hω : 0 ≤ Ω := by linarith
  have huu : (Ω - m) ^ 2 ≤ (a * q ^ 2) ^ 2 := by
    nlinarith [mul_nonneg hrem (add_nonneg hu hpositive)]
  have hl₁ : 2 * m * (a * q ^ 2 - (Ω - m)) ≤ max (2 * m * b) (a ^ 2) * q ^ 4 := by
    calc
      2 * m * (a * q ^ 2 - (Ω - m)) ≤ 2 * m * (b * q ^ 4) :=
        mul_le_mul_of_nonneg_left hquartic (by positivity)
      _ = (2 * m * b) * q ^ 4 := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_right (le_max_left _ _) (pow_nonneg hq 4)
  have hu₁ : (a * q ^ 2) ^ 2 ≤ max (2 * m * b) (a ^ 2) * q ^ 4 := by
    calc
      (a * q ^ 2) ^ 2 = a ^ 2 * q ^ 4 := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_right (le_max_right _ _) (pow_nonneg hq 4)
  have hbulk : |Ω ^ 2 - (m ^ 2 + 2 * m * a * q ^ 2)| ≤ max (2 * m * b) (a ^ 2) * q ^ 4 := by
    rw [abs_le]
    constructor <;> nlinarith [sq_nonneg (Ω - m), mul_nonneg (show 0 ≤ 2 * m by positivity) hrem]
  have htwice : |2 * Ω| = 2 * Ω := abs_of_nonneg (mul_nonneg (by norm_num) hω)
  have hsum : |ω + Ω| ≤ 2 * (m + a * q ^ 2) + e := by
    calc
      |ω + Ω| = |ω - Ω + 2 * Ω| := by
        congr 1
        ring
      _ ≤ |ω - Ω| + |2 * Ω| := abs_add_le _ _
      _ = |ω - Ω| + 2 * Ω := by rw [htwice]
      _ ≤ _ := by linarith
  have hdifference : |ω ^ 2 - Ω ^ 2| ≤ e * (2 * (m + a * q ^ 2) + e) := by
    rw [show ω ^ 2 - Ω ^ 2 = (ω - Ω) * (ω + Ω) by ring, abs_mul]
    exact mul_le_mul hsource hsum (abs_nonneg _) he
  calc
    |ω ^ 2 - (m ^ 2 + 2 * m * a * q ^ 2)| =
        |(Ω ^ 2 - (m ^ 2 + 2 * m * a * q ^ 2)) + (ω ^ 2 - Ω ^ 2)| := by
      congr 1
      ring
    _ ≤ _ := (abs_add_le _ _).trans (add_le_add hbulk hdifference)

/-- The two-step fringe and terminal records supply the finite correction
for the second-order comparison. -/
theorem second_order_boundary {cost hop tMinus tSame tPlus cosOne cosTwo variance
    left right : ℝ} (hfringe : cosTwo - (2 * cosOne ^ 2 - 1) =
      2 * variance + (left + right) / 2) :
    cost + 2 * tSame + tMinus - 2 * hop * cosOne - 2 * tSame * cosTwo -
        (tSame + tPlus) * left - (tSame + tMinus) * right =
      (cost + 2 * tSame + tMinus - 2 * hop * cosOne -
        2 * tSame * (2 * cosOne ^ 2 - 1)) -
      (4 * tSame * variance + (2 * tSame + tPlus) * left +
        (2 * tSame + tMinus) * right) := by
  linear_combination -2 * tSame * hfringe

end OPH.WallDispersion
