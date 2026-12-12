import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.OriginalFlag

/-- The same binary comparison of one signed difference at either end,
in any units. There is no order label or second scale available to f. -/
def Invariant (f : ℝ → Bool) : Prop :=
  ∀ c : ℝ, c ≠ 0 → ∀ z : ℝ, f (c * z) = f z

/-- A comparison of opening and closing readings which ignores both origin
and signed unit factors through an invariant comparison of the difference. -/
theorem affine_reduction (F : ℝ → ℝ → Bool)
    (aff : ∀ c : ℝ, c ≠ 0 → ∀ t a b : ℝ, F (c*a + t) (c*b + t) = F a b) :
    Invariant (F 0) ∧ ∀ a b : ℝ, F a b = F 0 (b-a) := by
  constructor
  · intro c hc z
    simpa using aff c hc 0 0 z
  · intro a b
    simpa [sub_eq_add_neg] using (aff 1 one_ne_zero (-a) a b).symm

noncomputable def unchanged (z : ℝ) : Bool := decide (z = 0)

theorem unchanged_invariant : Invariant unchanged := by
  intro c hc z
  simp [unchanged, mul_eq_zero, hc]

variable {x y d : ℝ} {f : ℝ → Bool}

theorem one_silent (inv : Invariant f) (split : f x ≠ f y) : x = 0 ∨ y = 0 := by
  by_cases hx : x = 0
  · exact Or.inl hx
  by_cases hy : y = 0
  · exact Or.inr hy
  apply False.elim
  apply split
  simpa [div_mul_cancel₀ x hy] using inv (x / y) (div_ne_zero hx hy) y

theorem whole (inv : Invariant f) (split : f x ≠ f y) (sum : x + y = d) (hd : d ≠ 0) :
    ((x = 0 ∧ y = d) ∨ (y = 0 ∧ x = d)) ∧ x ≠ d / 2 ∧ y ≠ d / 2 := by
  rcases one_silent inv split with h | h
  · exact ⟨Or.inl ⟨h, by linarith⟩, by intro; apply hd; linarith, by intro; apply hd; linarith⟩
  · exact ⟨Or.inr ⟨h, by linarith⟩, by intro; apply hd; linarith, by intro; apply hd; linarith⟩

theorem unchanged_iff (sum : x + y = d) (hd : d ≠ 0) :
    unchanged x ≠ unchanged y ↔ x = 0 ∨ y = 0 := by
  refine ⟨one_silent unchanged_invariant, ?_⟩
  rintro (hx | hy)
  · have hy : y = d := by linarith
    simp [unchanged, hx, hy, hd]
  · have hx : x = d := by linarith
    simp [unchanged, hx, hy, hd]

/-- Total flagged mass for two orders of weights w and 1-w. -/
noncomputable def mass (w : ℝ) (a b : Bool) : ℝ :=
  (if a then w else 0) + (if b then 1 - w else 0)

/-- Squared overlap after sign reversal on the flagged part and exact undo. -/
noncomputable def echo (p : ℝ) : ℝ := (1 - 2 * p)^2

theorem drop_iff (p : ℝ) : echo p < 1 ↔ 0 < p ∧ p < 1 := by
  unfold echo
  constructor
  · intro h
    constructor <;> nlinarith [sq_nonneg p, sq_nonneg (1-p)]
  · rintro ⟨hp, hp'⟩
    nlinarith [mul_pos hp (sub_pos.mpr hp')]

theorem split_iff_drop {w : ℝ} (hw : 0 < w) (hw' : w < 1) (a b : Bool) :
    a ≠ b ↔ echo (mass w a b) < 1 := by
  rw [drop_iff]
  cases a <;> cases b <;> simp [mass, hw, hw', sub_pos.mpr hw']

theorem equal_weights (a b : Bool) :
    echo (mass (1/2) a b) = if a = b then 1 else 0 := by
  cases a <;> cases b <;> norm_num [mass, echo]

/-- A measured drop suffices even without a separate test of the total. -/
theorem whole_of_drop {w : ℝ} (hw : 0 < w) (hw' : w < 1) (inv : Invariant f)
    (sum : x + y = d) (drop : echo (mass w (f x) (f y)) < 1) :
    d ≠ 0 ∧ ((x = 0 ∧ y = d) ∨ (y = 0 ∧ x = d)) ∧ x ≠ d / 2 ∧ y ≠ d / 2 := by
  have split := (split_iff_drop hw hw' _ _).mpr drop
  have hd : d ≠ 0 := by
    intro h
    apply split
    apply congrArg f
    rcases one_silent inv split with hx | hy <;> linarith
  exact ⟨hd, whole inv split sum hd⟩

/-- A second completed event supplies a reference on the same scale. -/
noncomputable def sameMagnitude (r z : ℝ) : Bool := decide (|z| = |r|)

theorem shared_scale {c : ℝ} (hc : c ≠ 0) (r z : ℝ) :
    sameMagnitude (c*r) (c*z) = sameMagnitude r z := by
  simp [sameMagnitude, abs_mul, mul_right_inj' (abs_ne_zero.mpr hc)]

variable {r : ℝ}

theorem reference_split (sum : x + y = d) (hd : d ≠ 0) (hr : r = x ∨ r = y) :
    sameMagnitude r x ≠ sameMagnitude r y ↔ x ≠ y := by
  refine ⟨fun split h => split (congrArg _ h), fun h => ?_⟩
  have ne : |x| ≠ |y| := by
    intro he
    rcases abs_eq_abs.mp he with he | he
    · exact h he
    · apply hd
      linarith
  rcases hr with rfl | rfl <;> simp [sameMagnitude, ne, Ne.symm ne]

theorem reference_echo (sum : x + y = d) (hd : d ≠ 0) (hr : r = x ∨ r = y) :
    echo (mass (1/2) (sameMagnitude r x) (sameMagnitude r y)) =
      if x = y then 1 else 0 := by
  rw [equal_weights]
  by_cases h : x = y
  · simp [h]
  · simp [h, (reference_split sum hd hr).mpr h]

/-- Both possible reference readings give perfect cancellation at quarters. -/
theorem quarter_counterfeit (hr : r = 1/4 ∨ r = 3/4) :
    echo (mass (1/2) (sameMagnitude r (1/4)) (sameMagnitude r (3/4))) = 0 ∧
      ¬ Invariant (sameMagnitude r) := by
  have sum : (1:ℝ)/4 + 3/4 = 1 := by norm_num
  constructor
  · rw [reference_echo sum one_ne_zero hr]
    norm_num
  · intro inv
    have split := (reference_split sum one_ne_zero hr).mpr (by norm_num)
    have := one_silent inv split
    norm_num at this

assert_no_sorry affine_reduction
assert_no_sorry whole
assert_no_sorry unchanged_iff
assert_no_sorry split_iff_drop
assert_no_sorry equal_weights
assert_no_sorry whole_of_drop
assert_no_sorry shared_scale
assert_no_sorry reference_echo
assert_no_sorry quarter_counterfeit

end ReciprocalSeam.OriginalFlag
