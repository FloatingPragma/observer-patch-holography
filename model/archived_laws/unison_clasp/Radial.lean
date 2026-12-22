import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
# A powered two-coordinate comparison

The residuals x, d are the half-sum minus the incoming central level m,
and the half-difference of the offers. A recorded gain f changes m to m+f.
The apparatus supplies a reserve before the choice of gain. We compare
only the source-first kinetic impulse, with squared amplitudes priced at
1/12. Preparation, free field evolution, readout and reset are separate.

The comparison sign survives the change of radius. Fairness still needs
a symmetric untied input. The inverse uses the recorded gain and the
physical output. It does not undo the load repair or a sharp reset.
-/

namespace UnisonClasp.Radial

noncomputable section

def normSq (x d : ℝ) : ℝ := x^2 + d^2

def reserve (m : ℝ) : ℝ := 1 + 2 * |m|

def debit (m f : ℝ) : ℝ := 2 * m * f + f^2

/-- R denotes a squared physical radius. -/
def advance (m f R : ℝ) : ℝ := R - debit m f

def inlet (m x d : ℝ) : ℝ := normSq x d + reserve m

def outlet (m f x d : ℝ) : ℝ := advance m f (inlet m x d)

/-- Every allowed gain leaves at least the original unpowered radius. -/
theorem affordable (m f : ℝ) (hf : |f| ≤ 1) : debit m f ≤ reserve m := by
  have bound : m * f ≤ |m| := calc
    m * f ≤ |m * f| := le_abs_self _
    _ = |m| * |f| := abs_mul _ _
    _ ≤ |m| * 1 := mul_le_mul_of_nonneg_left hf (abs_nonneg m)
    _ = |m| := mul_one _
  unfold debit reserve
  linarith [(sq_le_one_iff_abs_le_one f).mpr hf]

/-- Both endpoint gains suffice to force the bound on a reserve that
depends on m alone. -/
theorem minimal (m b : ℝ) :
    reserve m ≤ b ↔ debit m 1 ≤ b ∧ debit m (-1) ≤ b := by
  constructor
  · intro h
    exact ⟨(affordable m 1 (by simp)).trans h, (affordable m (-1) (by simp)).trans h⟩
  · rintro ⟨hp, hn⟩
    unfold debit at hp hn
    unfold reserve
    rcases le_total 0 m with h | h
    · rw [abs_of_nonneg h]
      linarith
    · rw [abs_of_nonpos h]
      linarith

/-- Excluding ties cannot make a strictly smaller uniform reserve work.
An unaffordable gain fails even at a strictly positive contrast. -/
theorem minimal_even_without_ties (m b : ℝ) :
    reserve m ≤ b ↔ ∀ x d f : ℝ, d ≠ 0 → |f| ≤ 1 →
      0 ≤ advance m f (normSq x d + b) := by
  constructor
  · intro h x d f _ hf
    unfold advance normSq
    linarith [affordable m f hf, sq_nonneg x, sq_nonneg d]
  · intro h
    have need (f : ℝ) (hf : |f| ≤ 1) : debit m f ≤ b := by
      by_contra! hlt
      have pos : 0 < (debit m f - b) / 2 := by linarith
      have bad := h 0 _ f (Real.sqrt_ne_zero'.mpr pos) hf
      unfold advance normSq at bad
      rw [Real.sq_sqrt pos.le] at bad
      linarith
    exact (minimal m b).mpr ⟨need 1 (by simp), need (-1) (by simp)⟩

theorem radii (m f x d : ℝ) (hd : d ≠ 0) (hf : |f| ≤ 1) :
    0 < normSq x d ∧ 0 < inlet m x d ∧ normSq x d ≤ outlet m f x d := by
  have h : 0 < normSq x d := add_pos_of_nonneg_of_pos (sq_nonneg x) (sq_pos_of_ne_zero hd)
  refine ⟨h, ?_, ?_⟩
  · unfold inlet reserve
    linarith [abs_nonneg m]
  · unfold outlet advance inlet
    linarith [affordable m f hf]

/-- Move a coordinate along its ray from squared radius a to b. -/
def radial (a b z : ℝ) : ℝ := Real.sqrt b / Real.sqrt a * z

theorem radial_norm (x d b : ℝ) (ha : 0 < normSq x d) (hb : 0 ≤ b) :
    normSq (radial (normSq x d) b x) (radial (normSq x d) b d) = b := by
  unfold radial
  change (_ * x)^2 + (_ * d)^2 = b
  rw [mul_pow, mul_pow, ← mul_add, div_pow, Real.sq_sqrt hb, Real.sq_sqrt ha.le]
  exact div_mul_cancel₀ b ha.ne'

theorem radial_sign (a b z : ℝ) (ha : 0 < a) (hb : 0 < b) :
    (0 < radial a b z ↔ 0 < z) ∧ (radial a b z < 0 ↔ z < 0) := by
  have hp := div_pos (Real.sqrt_pos.mpr hb) (Real.sqrt_pos.mpr ha)
  unfold radial
  refine ⟨mul_pos_iff_of_pos_left hp, ?_⟩
  simpa only [mul_neg, neg_pos] using (mul_pos_iff_of_pos_left (b := -z) hp)

/-- The output port angle has exactly the same strict choice as the raw coin. -/
theorem port_choice (m f x d : ℝ) (hd : d ≠ 0) (hf : |f| ≤ 1) :
    0 < radial (normSq x d) (outlet m f x d) d / Real.sqrt 3 ↔ 0 < d := by
  obtain ⟨h, _, ho⟩ := radii m f x d hd hf
  rw [div_pos_iff_of_pos_right (Real.sqrt_pos.mpr (by norm_num : (0:ℝ) < 3))]
  exact (radial_sign _ _ d h (h.trans_le ho)).1

/-- Energy balance uses both physical components. A common-quadrature
reading alone need not determine the payment. -/
theorem balance (m f x d : ℝ) (hd : d ≠ 0) (hf : |f| ≤ 1) :
    let before := radial (normSq x d) (inlet m x d)
    let after := radial (normSq x d) (outlet m f x d)
    (m^2 + normSq (before x) (before d)) / 12 =
      ((m + f)^2 + normSq (after x) (after d)) / 12 := by
  obtain ⟨h, hi, ho⟩ := radii m f x d hd hf
  dsimp only
  rw [radial_norm x d _ h hi.le, radial_norm x d _ h (h.le.trans ho)]
  unfold outlet advance debit
  ring

/-- For a separately identified closing baseline c, the signed meter
residual and an independently resolved, unwrapped port angle together
test the outgoing energy. The choice of c is an input to this test. -/
theorem readout (m f x d c close angle : ℝ) (hd : d ≠ 0) (hf : |f| ≤ 1)
    (meter : close = c + radial (normSq x d) (outlet m f x d) x)
    (port : angle = radial (normSq x d) (outlet m f x d) d / Real.sqrt 3) :
    (close - c)^2 + 3 * angle^2 = normSq x d + reserve m - debit m f := by
  obtain ⟨h, _, ho⟩ := radii m f x d hd hf
  have weight (z : ℝ) : 3 * (z / Real.sqrt 3)^2 = z^2 := by
    rw [div_pow, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 3)]
    ring
  rw [meter, add_sub_cancel_left, port, weight]
  exact radial_norm x d _ h (h.le.trans ho)

/-- At nonzero common residual x the close predicts the signed angle
without a separate radius calculation. -/
theorem predict_turn (m f x d c close angle : ℝ) (hx : x ≠ 0)
    (meter : close = c + radial (normSq x d) (outlet m f x d) x)
    (port : angle = radial (normSq x d) (outlet m f x d) d / Real.sqrt 3) :
    angle = ((close - c) * d / x) / Real.sqrt 3 := by
  rw [meter, add_sub_cancel_left, port]
  unfold radial
  rw [mul_right_comm _ x d, mul_div_cancel_right₀ _ hx]

theorem compose_radius (m f g R : ℝ) :
    advance (m+f) g (advance m f R) = advance m (f+g) R := by
  unfold advance debit
  ring

theorem undo_radius (m f R : ℝ) :
    advance (m+f) (-f) (advance m f R) = R := by
  rw [compose_radius, add_neg_cancel]
  simp [advance, debit]

/-- From the physical output radius and one output coordinate, recover
the corresponding powered input coordinate on the recorded branch. -/
theorem undo_coordinate (m f x d z : ℝ) (hd : d ≠ 0) (hf : |f| ≤ 1) :
    let s := outlet m f x d
    radial s (advance (m+f) (-f) s) (radial (normSq x d) s z) =
      radial (normSq x d) (inlet m x d) z := by
  obtain ⟨h, _, ho⟩ := radii m f x d hd hf
  have hs := Real.sqrt_ne_zero'.mpr (h.trans_le ho)
  unfold outlet at hs
  dsimp only [outlet]
  rw [undo_radius]
  unfold radial
  rw [← mul_assoc, div_mul_div_cancel₀ hs]

end

assert_no_sorry affordable
assert_no_sorry minimal
assert_no_sorry minimal_even_without_ties
assert_no_sorry radii
assert_no_sorry radial_norm
assert_no_sorry radial_sign
assert_no_sorry port_choice
assert_no_sorry balance
assert_no_sorry readout
assert_no_sorry predict_turn
assert_no_sorry compose_radius
assert_no_sorry undo_radius
assert_no_sorry undo_coordinate

end UnisonClasp.Radial
