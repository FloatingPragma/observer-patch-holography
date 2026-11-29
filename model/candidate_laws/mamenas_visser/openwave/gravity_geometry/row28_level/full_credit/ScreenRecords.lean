import Mathlib
import Mathlib.Util.AssertNoSorry

namespace MamenasVisser.ScreenRecords

/-- A sequence of contacts with exactly the given length. -/
inductive Route {V : Type*} (edge : V → V → Prop) : V → V → ℕ → Prop
  | stay (x) : Route edge x x 0
  | step {x y z n} : Route edge x y n → edge y z → Route edge x z (n+1)

/-- The two ends of an unordered edge, represented by any chosen orientation. -/
def Ends {E V : Type*} (l r : E → V) (e : E) (u v : V) : Prop :=
  (l e = u ∧ r e = v) ∨ (l e = v ∧ r e = u)

/-- Connections after substituting the four midpoint triangles of each old triangle.
For the cross edge the two nonshared endpoints must belong to an old edge. -/
inductive Fine {E V : Type*} (a : V → V → Prop) (l r : E → V) :
    V ⊕ E → V ⊕ E → Prop
  | out {e u v} (h : Ends l r e u v) : Fine a l r (.inl u) (.inr e)
  | into {e u v} (h : Ends l r e u v) : Fine a l r (.inr e) (.inl v)
  | cross {e f u v w} (he : Ends l r e u v) (hf : Ends l r f u w) (h : a v w) :
      Fine a l r (.inr e) (.inr f)

def label {E V : Type*} (d : V → ℕ) (l r : E → V) : V ⊕ E → ℕ
  | .inl v => 2 * d v
  | .inr e => d (l e) + d (r e)

theorem midpoint_label {E V : Type*} (d : V → ℕ) {l r : E → V} {e u v}
    (h : Ends l r e u v) : label d l r (.inr e) = d u + d v := by
  rcases h with ⟨hu,hv⟩ | ⟨hv,hu⟩ <;> simp [label, hu, hv, Nat.add_comm]

theorem lipschitz_fine {E V : Type*} {a : V → V → Prop} {l r : E → V}
    (d : V → ℕ) (edge : ∀ e, a (l e) (r e)) (symm : ∀ {u v}, a u v → a v u)
    (lip : ∀ {u v}, a u v → d v ≤ d u + 1)
    {x y} (h : Fine a l r x y) : label d l r y ≤ label d l r x + 1 := by
  have adj {e u v} (h : Ends l r e u v) : a u v := by
    rcases h with ⟨rfl,rfl⟩ | ⟨rfl,rfl⟩
    · exact edge e
    · exact symm (edge e)
  cases h with
  | out he =>
    rw [midpoint_label d he]; simp only [label]; have := lip (adj he); omega
  | into he =>
    rw [midpoint_label d he]; simp only [label]; have := lip (adj he); omega
  | cross he hf h =>
    rw [midpoint_label d he, midpoint_label d hf]
    have := lip h
    omega

theorem route_bound {V : Type*} {a : V → V → Prop} (d : V → ℕ)
    (lip : ∀ {u v}, a u v → d v ≤ d u + 1) {x y n}
    (h : Route a x y n) : d y ≤ d x + n := by
  induction h with
  | stay => simp
  | step _ edge ih => have := lip edge; omega

theorem lift_route {E V : Type*} {a : V → V → Prop} {l r : E → V}
    (mid : ∀ {u v}, a u v → ∃ e, Ends l r e u v) {x y n}
    (h : Route a x y n) : Route (Fine a l r) (.inl x) (.inl y) (2*n) := by
  induction h with
  | stay => exact Route.stay _
  | step _ edge ih =>
    obtain ⟨e, h⟩ := mid edge
    have lifted := (ih.step (Fine.out h)).step (Fine.into h)
    convert lifted using 1

/-- A shortest old path and its distance label certify the exact refined distance.
The lower bound applies even to shortcuts across the middle of any fine triangle. -/
theorem doubled_distance {E V : Type*} {a : V → V → Prop} {l r : E → V}
    (d : V → ℕ) (edge : ∀ e, a (l e) (r e)) (symm : ∀ {u v}, a u v → a v u)
    (lip : ∀ {u v}, a u v → d v ≤ d u + 1)
    (mid : ∀ {u v}, a u v → ∃ e, Ends l r e u v)
    {x y n} (walk : Route a x y n) (start : d x = 0) (finish : d y = n) :
    Route (Fine a l r) (.inl x) (.inl y) (2*n) ∧
    ∀ k, Route (Fine a l r) (.inl x) (.inl y) k → 2*n ≤ k := by
  refine ⟨lift_route mid walk, ?_⟩
  intro k h
  simpa [label,start,finish] using
    route_bound (label d l r) (lipschitz_fine d edge symm lip) h

/-- Of eight three-spoke mismatch patterns exactly one has all spokes closed. -/
theorem readable_patterns :
    Fintype.card {p : Fin 3 → Bool // p ≠ fun _ => true} = 7 := by decide

/-- Factor counts for independent, disjoint three-spoke stars in a fixed preparation. -/
theorem no_cut_fraction (n : ℕ) :
    (Fintype.card (Fin n → {p : Fin 3 → Bool // p ≠ fun _ => true}) : ℚ) /
      Fintype.card (Fin n → (Fin 3 → Bool)) = (7 / 8 : ℚ)^n := by
  simp only [Fintype.card_fun, Fintype.card_fin, Fintype.card_bool, readable_patterns]
  norm_num [Nat.cast_pow, div_pow]

/-- Three independent mismatch indicators per face. Adjacent faces share one
edge; their joint cut therefore costs five independent mismatches. -/
theorem cut_moments :
    (1/8:ℚ)*(1-1/8) = 7/64 ∧ (1/2:ℚ)^5 - (1/8)^2 = 1/64 := by norm_num

/-- Sum the variances and the covariances of the 3C/2 undirected neighbors.
All other pairs have disjoint indicators. -/
theorem total_cut_variance (cells edges : ℚ) (degree : 2*edges = 3*cells) :
    cells*(7/64) + 2*edges*(1/64) = 5*cells/32 := by rw [degree]; ring

/-- Removing a larger share of equal-capacity pixels increases the predicted Λ. -/
theorem omitted_pixels (x f g : ℝ) (pos : 0 ≤ x) (h : f ≤ g) (ok : g < 1) :
    x/(1-f) ≤ x/(1-g) := by
  exact div_le_div_of_nonneg_left pos (by linarith) (by linarith)

/-- A receiver outside an isolated cell cannot identify both written bits if its
two records agree on the shared tape. No choice of decoder repairs that loss. -/
theorem no_exterior_decoder {T R : Type*} (r : Bool → T → R) (t : T)
    (same : r true t = r false t) :
    ¬ ∃ decode : R → Bool, ∀ b, decode (r b t) = b := by
  rintro ⟨decode, h⟩
  have eq := congrArg decode same
  rw [h, h] at eq
  contradiction

/-- The supplied board index of a registered booking is unchanged for any finite tape,
even when the measured record in that board's fibre changes at every booking. -/
def service {S : ℕ → Type*} {Op : Type*} (update : ∀ L, Op → S L → S L)
    (s : Sigma S) (o : Op) : Sigma S := ⟨s.1, update s.1 o s.2⟩

theorem fixed_board {S : ℕ → Type*} {Op : Type*} (update : ∀ L, Op → S L → S L)
    (s : Sigma S) (ops : List Op) : (ops.foldl (service update) s).1 = s.1 := by
  induction ops generalizing s with
  | nil => rfl
  | cons op rest ih => exact ih (service update s op)

assert_no_sorry doubled_distance
assert_no_sorry no_cut_fraction
assert_no_sorry cut_moments
assert_no_sorry total_cut_variance
assert_no_sorry omitted_pixels
assert_no_sorry no_exterior_decoder
assert_no_sorry fixed_board

end MamenasVisser.ScreenRecords
