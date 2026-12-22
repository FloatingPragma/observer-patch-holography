import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Local order, quiet layers, kinetic cancellation and payment.
The straight segment rule, sign counts, energy prices and joint
measurement limits are inputs to this finite comparison. -/

namespace Shuttle.Rest

variable {ι : Type*}

/-- Earlier at a shared station implies strictly earlier layer. -/
def Legal (R : ι → ι → Prop) (t : ι → ℕ) : Prop :=
  ∀ i j, R i j → t i < t j

def Quiet (R : ι → ι → Prop) (f : ι → ℝ) : Prop :=
  ∀ i, (∀ j, ¬ R j i) → f i = 0

/-- Any minimal contact can be placed alone first. Apply with reversed
slot order for the last layer. Unoccupied layer numbers can be skipped. -/
theorem everyFirst (R : ι → ι → Prop) (f : ι → ℝ) (t₀ : ι → ℕ)
    (legal : Legal R t₀) :
    Quiet R f ↔ ∀ t : ι → ℕ, Legal R t →
      ∀ i, (∀ j, t i ≤ t j) → f i = 0 := by
  classical
  constructor
  · intro quiet t ok i first
    exact quiet i fun j h => (not_lt_of_ge (first j)) (ok j i h)
  · intro all i minimal
    let t (j : ι) := if j = i then 0 else t₀ j + 1
    have ok : Legal R t := by
      intro j k h
      have hk : k ≠ i := by
        rintro rfl
        exact minimal j h
      by_cases hj : j = i
      · simp [t, hj, hk]
      · simpa [t, hj, hk] using legal j k h
    exact all t ok i fun j => by simp [t]

/-- In a straight transfer layer the displacement of each carrier in
each component is a sum of signed transfers times route coefficients.
Waits have zero displacement in the chosen comoving frame. -/
theorem still {σ : Type*} (R : ι → ι → Prop) (f : ι → ℝ)
    (t : ι → ℕ) (s : Finset ι) (dt : ℝ) (v : σ → Fin 3 → ℝ)
    (route : σ → Fin 3 → ι → ℝ) (quiet : Quiet R f) (ok : Legal R t)
    (first : ∀ i ∈ s, ∀ j, t i ≤ t j) (duration : 0 < dt)
    (segments : ∀ a k, v a k * dt = ∑ i ∈ s, route a k i * f i) :
    ∀ a, v a = 0 := by
  intro a
  funext k
  have zero : ∀ i ∈ s, f i = 0 :=
    fun i hi => (everyFirst R f t ok).mp quiet t ok i (first i hi)
  have h : v a k * dt = 0 := by
    rw [segments]
    exact Finset.sum_eq_zero fun i hi => by rw [zero i hi, mul_zero]
  exact (mul_eq_zero.mp h).resolve_right duration.ne'

/-- Allow any kinetic law vanishing at rest, including different laws
on different tracks. Rest energy need only agree in total at the cuts. -/
theorem atRest (tracks : Finset ι) (v : ι → Fin 3 → ℝ)
    (kin : ι → (Fin 3 → ℝ) → ℝ) (p n : ℕ) (u w E : ℝ)
    (stillAtCut : ∀ a, v a = 0) (zero : ∀ a, kin a 0 = 0)
    (energy : E = p*u + n*w + ∑ a ∈ tracks, kin a (v a)) :
    E = p*u + n*w := by
  rw [energy, Finset.sum_eq_zero (fun a _ => by rw [stillAtCut a, zero a]), add_zero]

/-- Work W is paid out of the moving sector. I is all other net supply
before pressure work P and outward loss F. -/
theorem funding (E₀ E₁ M W I P F : ℝ) (start : E₀ = M) (finish : E₁ = M)
    (account : E₁ - E₀ = I - W - P - F)
    (pressure : 0 ≤ P) (loss : 0 ≤ F) : I = W + P + F ∧ W ≤ I := by
  constructor <;> linarith

/-- Apply to an individual interval or a common pair of aggregate prices. -/
theorem mixture (u D X Y : ℝ) (lo : 0 ≤ u) (hi : u ≤ 1)
    (first : D ≤ X) (mid : D ≤ Y) : D ≤ (1-u)*X + u*Y := by
  linarith [mul_le_mul_of_nonneg_left first (sub_nonneg.mpr hi),
    mul_le_mul_of_nonneg_left mid lo]

/-- The same mixture at every start. Sum before applying the two
simultaneous mean limits. No individual lower bound is assumed. -/
theorem panel (s : Finset ι) (X Y I : ι → ℝ) (u D : ℝ) (lo : 0 ≤ u) (hi : u ≤ 1)
    (paid : ∀ i ∈ s, (1-u)*X i + u*Y i ≤ I i)
    (first : s.card * D ≤ ∑ i ∈ s, X i) (mid : s.card * D ≤ ∑ i ∈ s, Y i) :
    s.card * D ≤ ∑ i ∈ s, I i := by
  have h := Finset.sum_le_sum paid
  rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum] at h
  exact (mixture u _ _ _ lo hi first mid).trans h

assert_no_sorry everyFirst
assert_no_sorry still
assert_no_sorry atRest
assert_no_sorry funding
assert_no_sorry mixture
assert_no_sorry panel
#print axioms still
#print axioms atRest
#print axioms funding
#print axioms panel

end Shuttle.Rest
