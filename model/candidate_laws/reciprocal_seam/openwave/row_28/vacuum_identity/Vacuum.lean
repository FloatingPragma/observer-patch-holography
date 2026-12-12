import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Order implication for the boundary test. The rate and local
positivity premises are supplied by the metric calculation, the mean
value theorem and continuity on the reconstructed patch. -/
namespace ReciprocalSeam.VacuumIdentity

def Secants (R : ℝ) (J derivative : ℝ → ℝ) : Prop :=
  ∀ a b, 0 ≤ a → a < b → b ≤ R →
    ∃ t, a < t ∧ t < b ∧ J b - J a = (b-a) * derivative t

theorem boundary {R : ℝ} (J A B : ℝ → ℝ)
    (h0 : J 0 = 0) (edge : J R = 0)
    (rate : Secants R J (fun x => A x + B x))
    (signs : ∀ x, 0 < x → x < R → 0 ≤ A x ∧ 0 ≤ B x)
    (localPositive : ∀ x, 0 < x → x < R → 0 < A x + B x →
      ∃ a b, 0 ≤ a ∧ a < b ∧ b ≤ R ∧ ∀ z, a < z → z < b → 0 < A z + B z) :
    (∀ x, 0 ≤ x → x ≤ R → J x = 0) ∧
    (∀ x, 0 < x → x < R → A x = 0 ∧ B x = 0) := by
  have hm : ∀ a b, 0 ≤ a → a ≤ b → b ≤ R → J a ≤ J b := by
    intro a b ha hab hb
    rcases hab.eq_or_lt with e | h
    · rw [e]
    obtain ⟨t,hl,hr,eq⟩ := rate a b ha h hb
    obtain ⟨u,v⟩ := signs t (ha.trans_lt hl) (hr.trans_le hb)
    exact sub_nonneg.mp (eq.symm ▸ mul_nonneg (sub_nonneg.mpr hab) (add_nonneg u v))
  have hz : ∀ x, 0 ≤ x → x ≤ R → J x = 0 := by
    intro x lo hi
    exact le_antisymm ((hm x R lo hi le_rfl).trans_eq edge)
      (h0.symm.trans_le (hm 0 x le_rfl lo hi))
  refine ⟨hz, ?_⟩
  intro x lo hi
  obtain ⟨u,v⟩ := signs x lo hi
  have h : A x+B x ≤ 0 := by
    by_contra! h
    obtain ⟨a,b,ha,hab,hb,hp⟩ := localPositive x lo hi h
    obtain ⟨t,hl,hr,eq⟩ := rate a b ha hab hb
    have hpos := mul_pos (sub_pos.mpr hab) (hp t hl hr)
    rw [hz a ha (hab.le.trans hb), hz b (ha.trans hab.le) hb] at eq
    linarith only [hpos,eq]
  exact ⟨by linarith, by linarith⟩

theorem constant {R : ℝ} {g : ℝ → ℝ} (hg : Secants R g (fun _ => 0))
    (x : ℝ) (lo : 0 ≤ x) (hi : x < R) : g x = g R := by
  obtain ⟨_,_,_,e⟩ := hg x R lo hi le_rfl
  linarith only [e]

assert_no_sorry boundary
assert_no_sorry constant

/-- The mean value theorem on the corrected inverse-square reading
gives a witness in the annulus. Nonnegative error terms there imply
that the inner boundary premise holds at the witness. -/
theorem annular {a R G_a G_R : ℝ} (J gain error : ℝ → ℝ)
    (ha : 0 ≤ a) (hr : a < R)
    (rate : ∃ t, a < t ∧ t < R ∧
      G_R - G_a = (R - a) * (gain t * J t + error t))
    (signs : ∀ t, a < t → t < R → 0 < gain t ∧ 0 ≤ J t ∧ 0 ≤ error t) :
    G_a ≤ G_R ∧ (G_a = G_R → ∃ t, a < t ∧ 0 < t ∧ t < R ∧ J t = 0) := by
  obtain ⟨t,hl,hu,rate⟩ := rate
  obtain ⟨hp,hj,he⟩ := signs t hl hu
  constructor
  · apply sub_nonneg.mp
    rw [rate]
    exact mul_nonneg (sub_nonneg.mpr hr.le) (add_nonneg (mul_nonneg hp.le hj) he)
  intro equal
  refine ⟨t,hl,ha.trans_lt hl,hu,?_⟩
  apply le_antisymm _ hj
  by_contra! h
  have hpos := mul_pos (sub_pos.mpr hr) (add_pos_of_pos_of_nonneg (mul_pos hp h) he)
  linarith only [rate, equal, hpos]

assert_no_sorry annular
end ReciprocalSeam.VacuumIdentity
