import Mathlib.Logic.Relation
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-! The hypotheses concern a real scalar carried unchanged through every
tested working contact. A stored transfer residual is an alternative.
Root reachability suffices; reciprocal contacts give the usual connected
undirected case. No embedding, distances or shared clock are used. -/
namespace OPH.FoldedBoundary

variable {X : Type*} {E : X → X → Prop}
abbrev Carries (E : X → X → Prop) (q : X → Bool → ℝ) : Prop :=
  ∀ {u v}, E u v → ∀ b, q u b = q v (!b)

/-- The index records parity of the number of working contacts traversed. -/
inductive Walk (E : X → X → Prop) (u : X) : X → Bool → Prop where
  | stay : Walk E u u false
  | step {v w p} : Walk E u v p → E v w → Walk E u w (!p)

def lane (p b : Bool) : Bool := if p then !b else b

private theorem next_lane (p b : Bool) : lane (!p) b = !(lane p b) := by
  cases p <;> cases b <;> rfl

theorem walk_exists {u v : X} (reach : Relation.ReflTransGen E u v) :
    ∃ p, Walk E u v p := by
  induction reach with
  | refl => exact ⟨false, .stay⟩
  | tail _ e ih =>
    obtain ⟨p,w⟩ := ih
    exact ⟨!p, .step w e⟩

theorem along_walk {q : X → Bool → ℝ} (carry : Carries E q) {u v : X}
    {p : Bool} (w : Walk E u v p) (b : Bool) : q u b = q v (lane p b) := by
  induction w with
  | stay => rfl
  | step _ e ih => rw [next_lane]; exact ih.trans (carry e _)

/-- A fixed bipartite colouring indexes the two components of the lifted
register graph. The same home-relative lane has the same standard everywhere. -/
theorem coloured_values {q : X → Bool → ℝ} (carry : Carries E q)
    (root : X) (reach : ∀ v, Relation.ReflTransGen E root v)
    (colour : X → Bool) (flip : ∀ {u v}, E u v → colour v = !(colour u)) :
    ∀ v b, q v b = if b = colour v then q root (colour root) else q root (!(colour root)) := by
  intro v b
  have both : q v (colour v) = q root (colour root) ∧
      q v (!(colour v)) = q root (!(colour root)) := by
    induction reach v with
    | refl => exact ⟨rfl,rfl⟩
    | tail _ e ih =>
      rw [flip e]
      exact ⟨(carry e _).symm.trans ih.1, (carry e _).symm.trans ih.2⟩
  cases h : colour v <;> cases b <;> simp [h] at both ⊢ <;> tauto

/-- One odd closed walk collapses the two root standards. Its entire
reachable component then assigns the very same scalar to both lanes. -/
theorem odd_component {q : X → Bool → ℝ} (carry : Carries E q) (root : X)
    (odd : Walk E root root true) (reach : ∀ v, Relation.ReflTransGen E root v) :
    ∀ v b, q v b = q root false := by
  have hroot : q root false = q root true := by
    simpa [lane] using along_walk (E := E) (q := q) carry odd false
  intro v b
  obtain ⟨p,w⟩ := walk_exists (reach v)
  have h₀ := along_walk (E := E) (q := q) carry w false
  have h₁ := along_walk (E := E) (q := q) carry w true
  cases p <;> cases b <;> simp [lane] at h₀ h₁ ⊢ <;> first
    | exact h₀.symm
    | exact h₁.symm.trans hroot.symm

/-- Any signed counts in any finite subregion have integral total in the
chosen nonzero unit when every summand has its positive or negative value. -/
theorem region_whole {ι : Type*} (region : Finset ι) (stock : ι → ℤ) (q : ι → ℝ)
    {e : ℝ} (unit : ∀ i ∈ region, q i = e ∨ q i = -e) :
    ∃ n : ℤ, (∑ i ∈ region, (stock i : ℝ) * q i) = (n : ℝ) * e := by
  classical
  let count := fun i => if q i = e then stock i else -stock i
  refine ⟨∑ i ∈ region, count i, ?_⟩
  push_cast
  rw [Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro i hi
  by_cases h : q i = e
  · simp [count, h]
  · have hn := (unit i hi).resolve_left h
    simp only [count, if_neg h, Int.cast_neg, hn, mul_neg, neg_mul]

/-- Opposite standards at one home suffice for every finite stock cut. -/
theorem coloured_region_whole {q : X → Bool → ℝ} (carry : Carries E q)
    (root : X) (reach : ∀ v, Relation.ReflTransGen E root v)
    (colour : X → Bool) (flip : ∀ {u v}, E u v → colour v = !(colour u))
    (opposite : q root (!(colour root)) = -q root (colour root))
    (region : Finset (X × Bool)) (stock : X × Bool → ℤ) :
    ∃ n : ℤ, (∑ i ∈ region, (stock i : ℝ) * q i.1 i.2) = (n : ℝ) * q root (colour root) := by
  apply region_whole region stock (fun i => q i.1 i.2)
  intro i _
  rw [coloured_values (E := E) (q := q) carry root reach colour flip i.1 i.2]
  split <;> simp [opposite]

theorem no_sharp_half {total e : ℝ} (unit : e ≠ 0)
    (whole : ∃ n : ℤ, total = (n : ℝ) * e) : total ≠ e / 2 := by
  obtain ⟨n, rfl⟩ := whole
  intro split
  have h : (2*(n : ℝ)-1)*e = 0 := by linarith
  have h' := (mul_eq_zero.mp h).resolve_right unit
  have hz : (2 : ℤ)*n = 1 := by exact_mod_cast (show 2*(n : ℝ)=1 by linarith)
  omega

/-- The balance correction in a single internal transfer is exactly the
difference of endpoint weights; its universal cancellation forces equality. -/
theorem transfer_without_residual (a b : ℝ) :
    (∀ s t : ℝ, (s-1)*a + (t+1)*b = s*a+t*b) ↔ a = b := by
  constructor
  · intro h
    linarith [h 0 0]
  · rintro rfl s t
    ring

end OPH.FoldedBoundary
