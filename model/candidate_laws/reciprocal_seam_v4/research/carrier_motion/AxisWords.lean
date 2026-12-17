import Mathlib.Analysis.Normed.Group.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
 Consequences of a measured word law on the registered instrument.
 The matrix enclosure is checked separately in axis_words.py.
-/
namespace ReciprocalSeamV4.AxisWords

variable {E F : Type} [NormedAddCommGroup E] [NormedAddCommGroup F]

/-- A residual certificate below one makes distinct launch comparisons
distinguishable. No positivity or stationarity is needed for this step. -/
theorem faithful (A : E →+ F) (L : F →+ E) (r : ℝ) (small : r < 1)
    (cert : ∀ z, ‖z - L (A z)‖ ≤ r * ‖z‖) :
    Function.Injective A := by
  intro x y same
  have h := cert (x - y)
  rw [map_sub, same, sub_self, map_zero, sub_zero] at h
  by_contra ne
  exact (not_lt_of_ge h) (by
    simpa using mul_lt_mul_of_pos_right small (norm_pos_iff.mpr (sub_ne_zero.mpr ne)))

omit [NormedAddCommGroup E] [NormedAddCommGroup F] in
/-- On realizable word laws every reading has a direct decoder.
This includes another home, a joint intervention or a volume bin. -/
theorem readout {T : Type} (A : E → F) (inj : Function.Injective A)
    (read : E → T) : ∃ d : Set.range A → T, ∀ x, d ⟨A x, x, rfl⟩ = read x := by
  refine ⟨fun y => read (Classical.choose y.property), ?_⟩
  intro x
  apply congrArg read
  apply inj
  exact Classical.choose_spec (show ∃ z, A z = A x from ⟨x, rfl⟩)

/-- Propagate count error and residual separately. -/
theorem allowance (A : E → F) (L : F →+ E) (x : E) (p : F) (r g δ : ℝ)
    (cert : ‖x - L (A x)‖ ≤ r) (gain : ∀ y, ‖L y‖ ≤ g * ‖y‖)
    (pos : 0 ≤ g) (sample : ‖A x - p‖ ≤ δ) :
    ‖x - L p‖ ≤ r + g * δ := by
  have h := (gain (A x - p)).trans (mul_le_mul_of_nonneg_left sample pos)
  rw [map_sub] at h
  have t := (norm_add_le (x - L (A x)) (L (A x) - L p)).trans (add_le_add cert h)
  rw [sub_add_sub_cancel] at t
  exact t

/-- The two-layer frame has strictly positive volume. -/
theorem gram (c : ℝ) (square : 5*c^2 = 1) (sign : 0 < c) :
    0 < 1 - 3*c^2 - 2*c^3 := by
  have h : c < 1 := by nlinarith
  nlinarith [congrArg (fun y : ℝ => y*c) square]

/-- The pair of disjoint nonzero-volume frequency intervals can be
tested without making a choice of units or of handedness. -/
theorem separate (a b : ℝ) (ha : 1955 / 10000 - 26 / 10000 ≤ a)
    (hb : b ≤ 1821 / 10000 + 26 / 10000) : b < a := by linarith

/-- If two launches agree on the entire retained prefix but have
different target readings, no deterministic function of that probability
law can serve as the universal reader. -/
theorem lost {X Y Z : Type} (a : X → Y) (q : X → Z) (x y : X)
    (eq : a x = a y) (ne : q x ≠ q y) : ¬ ∃ d : Y → Z, ∀ z, d (a z) = q z := by
  rintro ⟨d,hd⟩
  exact ne ((hd x).symm.trans ((congrArg d eq).trans (hd y)))

/-- The radar-diamond count contribution of a shell at delay r.
Weigh events by the inverse of the measured local rate factor. -/
def exposure (R r volume : ℝ) := 2 * max (R-r) 0 * volume

theorem weighted (R r rate lapse volume : ℝ) (hr : rate ≠ 0) (hl : lapse ≠ 0) :
    (rate * volume * (lapse * (2 * max (R-r) 0))) / (rate*lapse) =
    exposure R r volume := by
  unfold exposure
  field_simp

/-- On a discrete delay grid no point lies in the open interval (R,R+h).
The difference then counts exactly the volume through delay R. -/
theorem increment (R r h volume : ℝ) (pos : 0 < h) (grid : r ≤ R ∨ R+h ≤ r) :
    exposure (R+h) r volume - exposure R r volume =
      2*h*(if r ≤ R then volume else 0) := by
  unfold exposure
  rcases grid with a | a
  · rw [if_pos a, max_eq_left (by linarith : 0 ≤ R+h-r),
        max_eq_left (by linarith : 0 ≤ R-r)]
    ring
  · rw [if_neg (by linarith : ¬r ≤ R), max_eq_right (by linarith : R+h-r ≤ 0),
        max_eq_right (by linarith : R-r ≤ 0)]
    ring

/-- The same surface readings can accommodate two different central
three-volumes. A clock at half the normal radar distance distinguishes
them within the quadratic conformal family. -/
noncomputable def ratio (a : ℝ) := 1 + 3*a/5 + 9*a^2/35 + a^3/21

theorem larger (a : ℝ) (pos : 0 < a) : ratio 0 < ratio a := by
  unfold ratio
  nlinarith [mul_pos (mul_pos pos pos) pos]

theorem clock (a s : ℝ) (cal : s = 1+a/4) : ratio a = ratio (4*(s-1)) := by
  congr 1
  linarith

assert_no_sorry lost
assert_no_sorry weighted
assert_no_sorry increment
assert_no_sorry larger
assert_no_sorry clock
assert_no_sorry faithful
assert_no_sorry readout
assert_no_sorry allowance
assert_no_sorry gram
assert_no_sorry separate
end ReciprocalSeamV4.AxisWords
