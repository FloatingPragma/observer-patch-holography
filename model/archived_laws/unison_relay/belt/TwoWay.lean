import Mathlib.Data.Real.Archimedean
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-!
# Two intervention directions on a common pair of clocks

Home 1 closes at wall times g, home 11 at x + g Z. At local write g
either station can be the sender in a separate intervention. The other
station must show the effect by its write g+3. The clock interpretation
must be common to both directions and all compared gates. Whether the
law supplies the interventions and whether the deadlines refer to
physical signals are separate questions.
-/

namespace UnisonRelay.Belt.TwoWay

/-- A and B bound the launch advances in the respective sender's periods.
D is a travel floor in wall periods, common to both directions. The
actual advances and the available common floor d may vary with g. -/
def Responsive (x Z A B D g : ℝ) : Prop :=
  ∃ a b d : ℝ, a ≤ A ∧ b ≤ B ∧ D ≤ d ∧
    g - a + d ≤ x + (g + 3)*Z ∧ x + (g - b)*Z + d ≤ g + 3

theorem envelope {x Z A B D g : ℝ} (hz : 0 ≤ Z)
    (gate : Responsive x Z A B D g) :
    g - A + D ≤ x + (g + 3)*Z ∧ x + (g - B)*Z + D ≤ g + 3 := by
  obtain ⟨a,b,d,ha,hb,hd,h₁,h₂⟩ := gate
  constructor <;> linarith [mul_le_mul_of_nonneg_right hb hz]

/-- Cross the directions at different gates to eliminate the unknown offset. -/
theorem interval {x Z A B D l g : ℝ} (hz : 0 ≤ Z)
    (early : Responsive x Z A B D l) (late : Responsive x Z A B D g) :
    g-l-3-A + 2*D ≤ (g-l+3+B)*Z ∧ (g-l-3-B)*Z ≤ g-l+3+A - 2*D := by
  obtain ⟨hl₁,hl₂⟩ := envelope hz early
  obtain ⟨hg₁,hg₂⟩ := envelope hz late
  constructor <;> linarith

theorem gates_5_257 {x Z D : ℝ} (hz : 0 ≤ Z)
    (early : Responsive x Z 1 1 D 5) (late : Responsive x Z 1 1 D 257) :
    (0 ≤ D → 31/32 ≤ Z ∧ Z ≤ 32/31) ∧
    (2888/1000 ≤ D → 15861/16000 ≤ Z ∧ Z ≤ 15639/15500) := by
  obtain ⟨lower,upper⟩ := interval hz early late
  constructor <;> intro hD <;> constructor <;> linarith

theorem gates_5_257_exact_launch {x Z D : ℝ} (hz : 0 ≤ Z)
    (early : Responsive x Z 0 0 D 5) (late : Responsive x Z 0 0 D 257)
    (travel : 2888/1000 ≤ D) :
    31847/31875 ≤ Z ∧ Z ≤ 31153/31125 := by
  obtain ⟨lower,upper⟩ := interval hz early late
  constructor <;> linarith

/-- Sharpness for one-period advances. Every rate in the finite interval
fits the deadline inequalities even at *all* intermediate gates, with
one offset. This constructs a clock comparison only, not a repair run. -/
theorem finite_converse {Z D g : ℝ}
    (lower : 248 + 2*D ≤ 256*Z) (upper : 248*Z ≤ 256 - 2*D)
    (first : 5 ≤ g) (last : g ≤ 257) :
    Responsive (132*(1-Z)) Z 1 1 D g := by
  refine ⟨1,1,D,le_rfl,le_rfl,le_rfl,?_,?_⟩
  all_goals
    rcases le_total Z 1 with h|h
    · linarith [mul_nonneg (sub_nonneg.mpr first) (sub_nonneg.mpr h),
        mul_nonneg (sub_nonneg.mpr last) (sub_nonneg.mpr h)]
    · linarith [mul_nonneg (sub_nonneg.mpr first) (sub_nonneg.mpr h),
        mul_nonneg (sub_nonneg.mpr last) (sub_nonneg.mpr h)]

/-- Arbitrarily late interventions with the same offset, rate and finite
advance bounds. Only nonnegative travel time is assumed. -/
def Late (x Z A B : ℝ) : Prop :=
  ∀ n : ℕ, ∃ g : ℕ, n ≤ g ∧ 5 ≤ g ∧ Responsive x Z A B 0 g

private theorem bounded_slope {m r : ℝ}
    (later : ∀ n : ℕ, ∃ g : ℕ, n ≤ g ∧ (g:ℝ)*m ≤ r) : m ≤ 0 := by
  by_contra! pos
  obtain ⟨k,hk⟩ := exists_nat_gt (r/m)
  obtain ⟨g,hg,gate⟩ := later k
  have gt : r/m < (g:ℝ) := hk.trans_le (Nat.cast_le.mpr hg)
  exact (not_lt.mpr gate) ((div_lt_iff₀ pos).mp gt)

/-- A fixed relative rate is forced by the unbounded family.
No finite panel supplies this hypothesis. -/
theorem late_rate {x Z A B : ℝ} (hz : 0 ≤ Z) (later : Late x Z A B) :
    Z = 1 := by
  have upper : Z-1 ≤ 0 := by
    apply bounded_slope (r := 3 + B*Z - x)
    intro n
    obtain ⟨g,hg,_,hr⟩ := later n
    exact ⟨g,hg,by linarith [(envelope hz hr).2]⟩
  have lower : 1-Z ≤ 0 := by
    apply bounded_slope (r := A + x + 3*Z)
    intro n
    obtain ⟨g,hg,_,hr⟩ := later n
    exact ⟨g,hg,by linarith [(envelope hz hr).1]⟩
  linarith

/-- Nonstationary clocks t and s. All bounds here use a single time
unit, including the advances a and b. Only upper bounds on the three
successive periods are needed, even for increasing clocks. -/
theorem drift {t s : ℕ → ℝ} {g : ℕ} {a b D P H : ℝ}
    (pt : ∀ i, t (i+1) - t i ≤ P) (ps : ∀ i, s (i+1) - s i ≤ P)
    (ha : a ≤ H) (hb : b ≤ H) (travel : 0 ≤ D)
    (outward : t g - a + D ≤ s (g+3))
    (inward : s g - b + D ≤ t (g+3)) :
    |s g - t g| ≤ 3*P + H := by
  apply abs_le.mpr
  constructor
  · linarith [ps g, ps (g+1), ps (g+2)]
  · linarith [pt g, pt (g+1), pt (g+2)]

/-- Over any two observed gates the mean periods agree up to a term
inversely proportional to their separation. Individual periods may vary. -/
theorem mean_period {t s : ℕ → ℝ} {l g : ℕ} {P H : ℝ}
    (sep : l < g) (early : |s l - t l| ≤ 3*P + H)
    (late : |s g - t g| ≤ 3*P + H) :
    |(s g - s l) - (t g - t l)| / ((g:ℝ) - l) ≤
      2*(3*P + H) / ((g:ℝ) - l) := by
  apply div_le_div_of_nonneg_right _ (sub_nonneg.mpr (Nat.cast_le.mpr sep.le))
  obtain ⟨hl₁,hl₂⟩ := abs_le.mp early
  obtain ⟨hg₁,hg₂⟩ := abs_le.mp late
  apply abs_le.mpr
  constructor <;> linarith

assert_no_sorry envelope
assert_no_sorry interval
assert_no_sorry gates_5_257
assert_no_sorry gates_5_257_exact_launch
assert_no_sorry finite_converse
assert_no_sorry late_rate
assert_no_sorry drift
assert_no_sorry mean_period

end UnisonRelay.Belt.TwoWay
