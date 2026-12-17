import Mathlib.Analysis.Normed.Module.RCLike.Real
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry
import Mathlib.Tactic.NormNum

/-! A causal reading from a family of comparisons on a single parent diamond.
The clock chart, one common representation and its locality are hypotheses.
There is no identification of a first receipt with a photon. -/

namespace OPHDiamonds

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [Nontrivial E]

structure Region (E : Type*) where
  center : E
  radius : ℝ
  positive : 0 < radius

def inside (a b : Region E) : Prop :=
  dist a.center b.center + a.radius ≤ b.radius

def apart (a b : Region E) : Prop :=
  a.radius + b.radius < dist a.center b.center

def diamond (a : Region E) : Set (ℝ × E) :=
  {z | |z.1| + dist z.2 a.center < a.radius}

omit [NormedSpace ℝ E] [Nontrivial E] in
theorem inside_trans {a b c : Region E} (ab : inside a b) (bc : inside b c) :
    inside a c := by
  unfold inside at *
  linarith [dist_triangle a.center b.center c.center]

theorem ray (x y : E) {k : ℝ} (hk : 0 < k) :
    ∃ p : E, dist p x = k ∧ dist p y = k + dist x y := by
  by_cases h : x = y
  · subst y
    obtain ⟨v, hv⟩ := exists_norm_eq E hk.le
    exact ⟨v + x, by simp [dist_eq_norm, hv], by simp [dist_eq_norm, hv]⟩
  have hd : 0 < ‖x - y‖ := norm_pos_iff.mpr (sub_ne_zero.mpr h)
  let s := k / ‖x - y‖
  have hs : 0 < s := div_pos hk hd
  have he : s * ‖x - y‖ = k := div_mul_cancel₀ k hd.ne'
  refine ⟨s • (x - y) + x, ?_, ?_⟩
  · rw [dist_eq_norm, add_sub_cancel_right, norm_smul_of_nonneg hs.le, he]
  · have eq : s • (x - y) + (x - y) = (s + 1) • (x - y) := by
      rw [add_smul, one_smul]
    rw [dist_eq_norm, add_sub_assoc, eq, norm_smul_of_nonneg (by linarith : 0 ≤ s + 1), add_mul, he,
        one_mul, dist_eq_norm]

theorem separator {a b : Region E} (h : ¬inside a b) :
    ∃ g : Region E, inside g a ∧ apart g b := by
  unfold inside at h
  let d := dist a.center b.center
  obtain ⟨k,hk,hr⟩ := exists_between
    (show max 0 (b.radius - d) < a.radius from
      max_lt a.positive (by unfold d; linarith))
  obtain ⟨h0,h1⟩ := max_lt_iff.mp hk
  obtain ⟨p,px,py⟩ := ray a.center b.center h0
  obtain ⟨δ,hδ,hε⟩ := exists_between
    (show 0 < min (a.radius - k) (k + d - b.radius) from
      lt_min (by linarith) (by linarith))
  obtain ⟨l,r⟩ := lt_min_iff.mp hε
  refine ⟨⟨p,δ,hδ⟩, ?_, ?_⟩
  · change dist p a.center + δ ≤ a.radius
    linarith
  · change δ + b.radius < dist p b.center
    unfold d at r
    linarith

theorem diamond_iff (a b : Region E) : diamond a ⊆ diamond b ↔ inside a b := by
  constructor
  · intro h
    by_contra fail
    obtain ⟨g,hg,sep⟩ := separator fail
    unfold inside at hg
    unfold apart at sep
    have hx : ((0:ℝ),g.center) ∈ diamond a := by
      simp only [diamond, Set.mem_setOf_eq, abs_zero, zero_add]
      linarith [g.positive]
    have hy := h hx
    simp only [diamond, Set.mem_setOf_eq, abs_zero, zero_add] at hy
    linarith [g.positive]
  · intro ab z hz
    unfold inside at ab
    change |z.1| + dist z.2 a.center < a.radius at hz
    change |z.1| + dist z.2 b.center < b.radius
    linarith [dist_triangle z.2 a.center b.center]

/-- Each set lists all operators recovered for a subdiamond, in one representation. -/
structure Comparisons (E Op : Type*) [NormedAddCommGroup E] (parent : Region E) where
  ops : Region E → Set Op
  compatible : Op → Op → Prop
  isotony : ∀ a b, inside a b → inside b parent → ops a ⊆ ops b
  locality : ∀ a b, inside a parent → inside b parent → apart a b →
    ∀ x ∈ ops a, ∀ y ∈ ops b, compatible x y
  witness : ∀ a, inside a parent → ∃ x ∈ ops a, ∃ y ∈ ops a, ¬ compatible x y

variable {Op : Type*} {P : Region E}

theorem inclusion_iff (A : Comparisons E Op P) {a b : Region E}
    (ha : inside a P) (hb : inside b P) :
    A.ops a ⊆ A.ops b ↔ inside a b := by
  refine ⟨?_, fun h => A.isotony a b h hb⟩
  intro sub
  by_contra fail
  obtain ⟨g,hg,sep⟩ := separator fail
  have gp := inside_trans hg ha
  obtain ⟨x,hx,y,hy,hn⟩ := A.witness g gp
  exact hn (A.locality g b gp hb sep x hx y (sub (A.isotony g a hg ha hy)))

theorem recorded_order {Event : Type*} (A : Comparisons E Op P)
    (precedes : Event → Event → Prop) (pos : Event → E) (time : Event → ℝ)
    (cut : ℝ) (prior : ∀ e, cut < time e)
    (chart : ∀ e f, precedes e f ↔ dist (pos e) (pos f) ≤ time f - time e)
    (covered : ∀ e, dist (pos e) P.center + (time e - cut) ≤ P.radius)
    (e f : Event) :
    precedes e f ↔ A.ops ⟨pos e, time e - cut, sub_pos.mpr (prior e)⟩ ⊆
      A.ops ⟨pos f, time f - cut, sub_pos.mpr (prior f)⟩ := by
  have hp (u : Event) : inside ⟨pos u, time u - cut, sub_pos.mpr (prior u)⟩ P := covered u
  rw [chart, inclusion_iff A (hp e) (hp f)]
  simp only [inside]
  constructor <;> intro h <;> linarith

/-- A direct test for distinct receivers. D is the measured first count.
The geometric and clock inequalities are checked on the selected fit. -/
theorem receipt_inclusion (A : Comparisons E Op P) {a b : Region E}
    (ha : inside a P) (hb : inside b P) (m n D : ℕ) (ε : ℝ)
    (early : (D : ℝ) - 1 + ε < dist a.center b.center)
    (late : dist a.center b.center < (D : ℝ) - ε)
    (gap : |(b.radius - a.radius) - ((n : ℝ) - m)| < ε) :
    m + D ≤ n ↔ A.ops a ⊆ A.ops b := by
  rw [inclusion_iff A ha hb]
  unfold inside
  obtain ⟨l,r⟩ := abs_lt.mp gap
  constructor
  · intro h
    have h' : (m : ℝ) + D ≤ n := by exact_mod_cast h
    linarith
  · intro h
    by_contra fail
    have h' : (n : ℝ) + 1 ≤ (m : ℝ) + D := by
      exact_mod_cast Nat.succ_le_of_lt (lt_of_not_ge fail)
    linarith

/-- Two attended reports two counts apart force the omitted middle reading. -/
theorem bracket_home (lo x hi : ℕ) (left : x ≤ lo + 1) (right : hi ≤ x + 1)
    (split : hi = lo + 2) : x = lo + 1 := by
  omega

assert_no_sorry bracket_home
assert_no_sorry receipt_inclusion
assert_no_sorry separator
assert_no_sorry diamond_iff
assert_no_sorry inclusion_iff
assert_no_sorry recorded_order

end OPHDiamonds
