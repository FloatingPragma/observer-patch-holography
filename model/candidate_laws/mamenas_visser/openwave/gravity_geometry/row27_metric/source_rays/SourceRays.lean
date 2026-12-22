import Mathlib.Algebra.BigOperators.Field
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Util.AssertNoSorry

namespace MVSourceRay

/-- At Q=0 the antipodal port has both native generator terms zero. -/
theorem antipodal_generator {M : Type*} [Ring M] (a : M) :
    a + (-a) = 0 ∧ a * (-a) - (-a) * a = 0 := by simp

/-- Even a remote-dependent posted bit cannot change the outgoing material
at an identity seam. The observable may contain all internal receiver records. -/
theorem inert_handoff {A B Y : Type*} (record : B → Y)
    (mark : A → B → Bool) (a a' : A) (b : B)
    (service : Bool → B → B) (fixed : ∀ flag, service flag b = b) :
    record (service (mark a b) b) = record (service (mark a' b) b) := by
  simp only [fixed]

/-- A local state may contain the complete chronological receiver transcript.
All-time agreement follows even though a boundary word outside this transcript
can depend on both material preparations. -/
theorem complete_interior {N F : Type*} (steps : List (N × F → N × F))
    (respects : ∀ f ∈ steps, ∀ x y : N × F, x.2 = y.2 → (f x).2 = (f y).2)
    (x y : N × F) (same : x.2 = y.2) :
    (steps.foldl (fun v f => f v) x).2 = (steps.foldl (fun v f => f v) y).2 := by
  induction steps generalizing x y with
  | nil => exact same
  | cons f fs ih =>
    simp only [List.foldl_cons]
    apply ih (fun g hg => respects g (List.mem_cons_of_mem f hg))
    exact respects f (by simp) x y same

/-- Along the enumerated path an internal material packet can wait or
move to a neighboring path index. Any forward crossing visits the middle index. -/
theorem visits_middle (x : ℕ → ℤ) (a : ℤ)
    (step : ∀ n, x (n+1) ≤ x n + 1) (left : x 0 ≤ a) (n : ℕ)
    (right : a ≤ x n) : ∃ k ≤ n, x k = a := by
  induction n with
  | zero =>
    exact ⟨0, Nat.le_refl _, le_antisymm left right⟩
  | succ n ih =>
    by_cases h : a ≤ x n
    · obtain ⟨k, hk, eq⟩ := ih h
      exact ⟨k, hk.trans (Nat.le_succ n), eq⟩
    · have near := step n
      exact ⟨n+1, Nat.le_refl _, by omega⟩

/-- In a mixture with weight q on a silent preparation the probability of
arrival is at most 1−q at every deadline, regardless of the active distribution. -/
theorem quiet_ceiling (q a : ℝ) (weight : q ≤ 1) (event : a ≤ 1) :
    q*0+(1-q)*a ≤ 1-q := by
  have := mul_le_mul_of_nonneg_left event (by linarith : 0 ≤ 1-q)
  simpa using this

/-- One higher-source reading above the all-time ceiling excludes every
common or source-specific horizontal change of the low-source time coordinate. -/
theorem no_time_relabel {T : Type*} (low high : T → ℝ) (bound : ℝ)
    (ceiling : ∀ t, low t ≤ bound) (t : T) (above : bound < high t) :
    ¬∃ relabel : T → T, ∀ s, high s = low (relabel s) := by
  rintro ⟨f, h⟩
  have h' := ceiling (f t)
  rw [← h t] at h'
  linarith

/-- Common events drop out when two observers at equal topological depth
count their signed detection imbalance. -/
theorem coincident_cancel (both aonly bonly : ℝ) :
    (aonly+both)-(bonly+both)=aonly-bonly := by ring

/-- Four separately accessible physical source responses determine the
specified fixed-marginal high-minus-low intervention for any local event. -/
theorem source_interaction (a b c d : ℝ) :
    (35*a+13*b+13*c+11*d)/72-(29*a+19*b+19*c+5*d)/72=(a-b-c+d)/12 := by ring

/-- Conditioning the independently stopped polarimeters on time gives the
same expected indicator as a weighted histogram of their ordinary readings. -/
theorem finite_clock_calibration {S : Type*} [Fintype S]
    (prob left right : S → ℝ) (eq : ∀ s, left s = right s) :
    ∑ s, prob s*left s = ∑ s, prob s*right s := by simp only [eq]

/-- A receiver-only correct guess in each of two equiprobable preparation
classes gives a population advantage when their joint lower counts exceed one. -/
theorem local_private_advantage (sham launch lowerA lowerB : ℝ)
    (a : lowerA ≤ sham) (b : lowerB ≤ launch) (works : 1 < lowerA+lowerB) :
    1/2 < (sham+launch)/2 := by linarith

/-- Unequal fixed outlets can acquire a different signed difference at a
different brightness even when their relative fraction stays exactly fixed. -/
theorem common_attenuation (a b bright dim : ℝ) :
    (bright*a-bright*b)-(dim*a-dim*b)=(bright-dim)*(a-b) ∧
    (bright*a)*(dim*b)-(dim*a)*(bright*b)=0 := by constructor <;> ring

/-- The normalized signed shift is determined by the cross product of the
independently measured private receiver increments at each source. -/
theorem outlet_fraction (ah bh al bl : ℝ) (hh : ah+bh≠0) (hl : al+bl≠0) :
    ah/(ah+bh)-al/(al+bl)=(ah*bl-al*bh)/((ah+bh)*(al+bl)) := by
  field_simp
  ring

/-- In a mixture determinant the equal-input term cancels and only cross
responses between distinct physical source preparations remain. -/
theorem mixture_minor (h₁ h₂ l₁ l₂ a₁ b₁ a₂ b₂ : ℝ) :
    (h₁*a₁+h₂*a₂)*(l₁*b₁+l₂*b₂)-(l₁*a₁+l₂*a₂)*(h₁*b₁+h₂*b₂) =
      (h₁*l₂-h₂*l₁)*(a₁*b₂-a₂*b₁) := by ring

assert_no_sorry antipodal_generator
assert_no_sorry inert_handoff
assert_no_sorry complete_interior
assert_no_sorry visits_middle
assert_no_sorry quiet_ceiling
assert_no_sorry no_time_relabel
assert_no_sorry coincident_cancel
assert_no_sorry source_interaction
assert_no_sorry finite_clock_calibration
assert_no_sorry local_private_advantage
assert_no_sorry common_attenuation
assert_no_sorry outlet_fraction
assert_no_sorry mixture_minor

end MVSourceRay
