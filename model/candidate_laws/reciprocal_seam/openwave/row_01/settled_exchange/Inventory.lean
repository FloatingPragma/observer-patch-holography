import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-! Excess readings relative to a specified sharp reference. All response
coefficients are arbitrary reals. The unit tested here is the difference of
the two weak single readings, not a prescribed parent response. -/

namespace ReciprocalSeam.SettledExchange

def Multiple (g x : ℝ) : Prop := ∃ n : ℤ, x = g * n

/-- A nonzero gap has neither signed half in its integer span. -/
theorem excludes_half {g x : ℝ} (gap : g ≠ 0) (h : Multiple g x) :
    x ≠ g / 2 ∧ x ≠ -(g / 2) := by
  obtain ⟨n, rfl⟩ := h
  constructor
  · intro eq
    have hn : (2 : ℝ) * n = 1 := by
      apply mul_left_cancel₀ gap
      linarith
    have hi : (2 : ℤ) * n = 1 := by exact_mod_cast hn
    omega
  · intro eq
    have hn : (2 : ℝ) * n = -1 := by
      apply mul_left_cancel₀ gap
      linarith
    have hi : (2 : ℤ) * n = -1 := by exact_mod_cast hn
    omega

/-- A regional count on one sharp alternative. Vacancies contribute zero.
Each double contributes one of each weak label to the additive response. -/
structure Inventory where
  colours : ℕ
  upper : ℕ
  lower : ℕ
  doubles : ℕ

def C (s : Inventory) : ℤ := s.colours
def W (s : Inventory) : ℤ := s.upper + s.lower + 2 * (s.doubles : ℤ)
def K (s : Inventory) : ℤ := s.lower + (s.doubles : ℤ)
def index (s : Inventory) : ℤ := 2 * C s - 3 * W s

noncomputable def charge (c u l : ℝ) (s : Inventory) : ℝ :=
  c * s.colours + u * s.upper + l * s.lower + (u + l) * s.doubles

/-- The order of every difference is observed minus reference. -/
theorem inventory_formula (c u l : ℝ) (s r : Inventory) :
    charge c u l s - charge c u l r =
      c * (↑(C s - C r) : ℝ) + u * (↑(W s - W r) : ℝ) +
      (l - u) * (↑(K s - K r) : ℝ) := by
  unfold charge C W K
  push_cast
  ring

theorem fixed_inventory (c u l : ℝ) (s r : Inventory)
    (hc : C s = C r) (hw : W s = W r) :
    charge c u l s - charge c u l r = (l - u) * (↑(K s - K r) : ℝ) := by
  rw [inventory_formula, hc, hw]
  simp

/-- An arbitrary sharp reference on the same number of weak single sites.
The two preparations need not have the same order of labels. -/
theorem weak_medium (u l : ℝ) (a b ar br : ℕ) (same : a + b = ar + br) :
    (u * a + l * b) - (u * ar + l * br) =
      (l - u) * (↑((b : ℤ) - br) : ℝ) := by
  have h := fixed_inventory 0 u l ⟨0,a,b,0⟩ ⟨0,ar,br,0⟩ rfl
    (by unfold W; dsimp only; omega)
  simpa [charge, K] using h

theorem weak_medium_excludes_half (u l : ℝ) (different : l ≠ u)
    (a b ar br : ℕ) (same : a + b = ar + br) :
    (u * a + l * b) - (u * ar + l * br) ≠ (l - u) / 2 ∧
    (u * a + l * b) - (u * ar + l * br) ≠ -((l - u) / 2) :=
  excludes_half (sub_ne_zero.mpr different) ⟨_, weak_medium u l a b ar br same⟩

/-- Equal values of 2C−3W allow exactly differences (3k, 2k).
In fact k = ΔC−ΔW, including when the net transport is negative. -/
theorem index_iff (s r : Inventory) :
    index s = index r ↔ ∃ k : ℤ, C s - C r = 3 * k ∧ W s - W r = 2 * k := by
  unfold index
  constructor
  · intro h
    exact ⟨(C s - C r) - (W s - W r), by omega, by omega⟩
  · rintro ⟨k, hk, hw⟩
    omega

/-- The residual when only the index is fixed is k times the trace. -/
theorem index_formula (c u l : ℝ) (s r : Inventory) (same : index s = index r) :
    ∃ k : ℤ, C s - C r = 3 * k ∧ W s - W r = 2 * k ∧
      charge c u l s - charge c u l r =
        (l - u) * (↑(K s - K r - k) : ℝ) + k * (3 * c + u + l) := by
  obtain ⟨k, hc, hw⟩ := (index_iff s r).mp same
  refine ⟨k, hc, hw, ?_⟩
  rw [inventory_formula, hc, hw]
  push_cast
  ring

theorem balanced_index (c u l : ℝ) (balance : 3 * c + u + l = 0)
    (s r : Inventory) (same : index s = index r) :
    ∃ k : ℤ, C s - C r = 3 * k ∧ W s - W r = 2 * k ∧
      charge c u l s - charge c u l r = (l - u) * (↑(K s - K r - k) : ℝ) := by
  obtain ⟨k, hc, hw, h⟩ := index_formula c u l s r same
  exact ⟨k, hc, hw, by simpa [balance] using h⟩

/-- Necessity is witnessed by three colours and a double versus empty
slots. This quantifies over all inventory pairs, without a reachability claim. -/
theorem multiple_for_all_iff (c u l : ℝ) :
    (∀ s r : Inventory, index s = index r →
      Multiple (l - u) (charge c u l s - charge c u l r)) ↔
    Multiple (l - u) (3 * c + u + l) := by
  constructor
  · intro h
    have witness := h ⟨3,0,0,1⟩ ⟨0,0,0,0⟩ (by decide)
    have eq : charge c u l ⟨3,0,0,1⟩ - charge c u l ⟨0,0,0,0⟩ = 3 * c + u + l := by
      norm_num [charge]
      ring
    rwa [eq] at witness
  · rintro ⟨m, hm⟩ s r same
    obtain ⟨k, _, _, h⟩ := index_formula c u l s r same
    refine ⟨K s - K r - k + k * m, ?_⟩
    rw [h, hm]
    push_cast
    ring

theorem index_excludes_half (c u l : ℝ) (balance : 3 * c + u + l = 0)
    (different : l ≠ u) (s r : Inventory) (same : index s = index r) :
    charge c u l s - charge c u l r ≠ (l - u) / 2 ∧
    charge c u l s - charge c u l r ≠ -((l - u) / 2) := by
  obtain ⟨k, _, _, h⟩ := balanced_index c u l balance s r same
  exact excludes_half (sub_ne_zero.mpr different) ⟨_, h⟩

/-- At fixed gap one the remaining freedom is precisely the colour
coefficient multiplying the difference of the two material indices. -/
theorem unit_gap_formula (c : ℝ) (s r : Inventory) :
    2 * (charge c ((-3*c-1)/2) ((1-3*c)/2) s -
         charge c ((-3*c-1)/2) ((1-3*c)/2) r) =
      c * (↑(index s - index r) : ℝ) +
        (↑(2 * (K s - K r) - (W s - W r)) : ℝ) := by
  rw [inventory_formula]
  unfold index
  push_cast
  ring

/-- If the index changes, a trace-balanced response with nonzero colour,
nonzero parent and gap one gives a sharp half of one sign. This varies
the response law while holding both measured inventories fixed. -/
theorem changed_index_half (s r : Inventory) (changed : index s ≠ index r) :
    ∃ c u l : ℝ, c ≠ 0 ∧ 3 * c + u + l = 0 ∧ u + l ≠ 0 ∧ l - u = 1 ∧
      (charge c u l s - charge c u l r = 1 / 2 ∨
       charge c u l s - charge c u l r = -(1 / 2)) := by
  let j : ℝ := ↑(index s - index r)
  let bias : ℝ := ↑(2 * (K s - K r) - (W s - W r))
  have hj : j ≠ 0 := by
    unfold j
    exact_mod_cast (sub_ne_zero.mpr changed)
  obtain ⟨t, sign, hne⟩ : ∃ t : ℝ, (t = 1 ∨ t = -1) ∧ t ≠ bias := by
    by_cases h : (1 : ℝ) = bias
    · exact ⟨-1, Or.inr rfl, by linarith⟩
    · exact ⟨1, Or.inl rfl, h⟩
  let c := (t - bias) / j
  have hc : c ≠ 0 := div_ne_zero (sub_ne_zero.mpr hne) hj
  refine ⟨c, (-3*c-1)/2, (1-3*c)/2, hc, by ring, ?_, by ring, ?_⟩
  · intro h
    apply hc
    linarith
  have out := unit_gap_formula c s r
  have target : c * j + bias = t := by
    unfold c
    rw [div_mul_cancel₀ _ hj]
    ring
  rw [target] at out
  rcases sign with pos | neg
  · left; linarith
  · right; linarith

/-- Equality of indices is the exact criterion for exclusion uniformly
over this family. It need not be necessary for a single fixed table. -/
theorem universal_exclusion_iff (s r : Inventory) :
    index s = index r ↔
    ∀ c u l : ℝ, c ≠ 0 → 3 * c + u + l = 0 → l ≠ u →
      charge c u l s - charge c u l r ≠ (l - u) / 2 ∧
      charge c u l s - charge c u l r ≠ -((l - u) / 2) := by
  constructor
  · exact fun h c u l _ bal gap => index_excludes_half c u l bal gap s r h
  intro allTables
  by_contra changed
  obtain ⟨c, u, l, hc, bal, _, gap, half⟩ := changed_index_half s r changed
  have excl := allTables c u l hc bal (by linarith)
  rw [gap] at excl
  exact half.elim excl.1 excl.2

noncomputable def against (x y ref : ℝ) : ℝ × ℝ := (x - ref, y - ref)

def OneSite (g : ℝ) (pair : ℝ × ℝ) : Prop := pair = (g, 0) ∨ pair = (0, g)

/-- Raw excess of a double and a vacancy before their conversion. -/
theorem before (u l : ℝ) :
    against (u + l) 0 u = (l, -u) ∧ against (u + l) 0 l = (u, -l) := by
  simp [against]

/-- Every requested pair of real excesses can occur in this arithmetic
family before service. The registered calibration is just one member. -/
theorem before_arbitrary (x y : ℝ) :
    ∃ u l : ℝ, against (u + l) 0 u = (x, y) ∧ l - u = x + y :=
  ⟨-y, x, by rw [(before (-y) x).1, neg_neg], by ring⟩

/-- Opposite weak responses allow two sharp halves of the gap before
service, even though their sum (the double response) is zero. -/
theorem before_halves (u l : ℝ) (opposite : l = -u) :
    u + l = 0 ∧
    against (u + l) 0 u = ((l - u) / 2, (l - u) / 2) ∧
    against (u + l) 0 l = (-((l - u) / 2), -((l - u) / 2)) := by
  rw [(before u l).1, (before u l).2, opposite]
  simp only [Prod.mk.injEq]
  refine ⟨by ring, ⟨by ring, by ring⟩, ⟨by ring, by ring⟩⟩

/-- Subtracting an arbitrary price per load cancels at equal loads. -/
theorem same_load_residual (q r α : ℝ) (n : ℕ) :
    (q - α * n) - (r - α * n) = q - r := by ring

/-- Subtract half the parent per load before choosing an upper reference.
The two halves are residuals, with a reference changed by load. -/
theorem half_residuals (u l : ℝ) :
    let α := (u + l) / 2
    against ((u + l) - α * 2) (0 - α * 0) (u - α * 1) =
      ((l - u) / 2, (l - u) / 2) := by
  simp only [against, Prod.mk.injEq]
  constructor <;> ring

/-- Every sharp strict output is one upper and one lower in either order.
This hypothesis is about the output labels, independent of their values. -/
theorem after_strict (u l x y : ℝ)
    (outcome : (x = u ∧ y = l) ∨ (x = l ∧ y = u)) :
    OneSite (l - u) (against x y u) ∧ OneSite (-(l - u)) (against x y l) := by
  rcases outcome with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ <;> simp [OneSite, against, neg_sub]

/-- Coincidence with either sign of the vacancy-referenced parent is
precisely the additional neutral-product condition. -/
theorem gap_matches_parent_iff (u l : ℝ) :
    (l - u = u + l ∨ l - u = -(u + l)) ↔ (u = 0 ∨ l = 0) := by
  constructor
  · rintro (h | h)
    · left; linarith
    · right; linarith
  · rintro (h | h)
    · left; linarith
    · right; linarith

end ReciprocalSeam.SettledExchange

#print axioms ReciprocalSeam.SettledExchange.inventory_formula
#print axioms ReciprocalSeam.SettledExchange.fixed_inventory
#print axioms ReciprocalSeam.SettledExchange.weak_medium_excludes_half
#print axioms ReciprocalSeam.SettledExchange.index_iff
#print axioms ReciprocalSeam.SettledExchange.index_formula
#print axioms ReciprocalSeam.SettledExchange.balanced_index
#print axioms ReciprocalSeam.SettledExchange.multiple_for_all_iff
#print axioms ReciprocalSeam.SettledExchange.index_excludes_half
#print axioms ReciprocalSeam.SettledExchange.changed_index_half
#print axioms ReciprocalSeam.SettledExchange.universal_exclusion_iff
#print axioms ReciprocalSeam.SettledExchange.before_arbitrary
#print axioms ReciprocalSeam.SettledExchange.before_halves
#print axioms ReciprocalSeam.SettledExchange.same_load_residual
#print axioms ReciprocalSeam.SettledExchange.half_residuals
#print axioms ReciprocalSeam.SettledExchange.after_strict
#print axioms ReciprocalSeam.SettledExchange.gap_matches_parent_iff
