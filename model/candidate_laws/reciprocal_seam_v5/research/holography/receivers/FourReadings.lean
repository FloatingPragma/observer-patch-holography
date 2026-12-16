import Mathlib.Analysis.Normed.Module.HahnBanach
import Mathlib.LinearAlgebra.Dimension.Finite
import Mathlib.Data.Fin.VecNotation
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Seven named home reports. The centre is translated to zero. The two extra
origins X and Y need not have any specified distance from each other. -/
namespace ReciprocalSeamV5.FourReadings
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

structure Readings (a b c z x y : E) : Prop where
  ha : ‖a‖ = 1
  hb : ‖b‖ = 1
  hc : ‖c‖ = 1
  hbc : ‖b-c‖ = 2
  hz : ‖z‖ = 3728
  hza : ‖z-a‖ = 3727
  hzb : ‖z-b‖ = 3727
  hzc : ‖z-c‖ = 3727
  hx : ‖x‖ = 9131
  hxa : ‖x-a‖ = 9130
  hxb : ‖x-b‖ = 9132
  hxc : ‖x-c‖ = 9132
  hxz : ‖x-z‖ = 7395
  hy : ‖y‖ = 11901
  hya : ‖y-a‖ = 11902
  hyb : ‖y-b‖ = 11900
  hyc : ‖y-c‖ = 11900
  hyz : ‖y-z‖ = 10237

private theorem expose (v : E) : ∃ f : E →L[ℝ] ℝ, f v = ‖v‖ ∧
    ∀ w, -‖w‖ ≤ f w ∧ f w ≤ ‖w‖ := by
  obtain ⟨f,h,e⟩ := exists_dual_vector'' ℝ v
  refine ⟨f,e,fun w => ?_⟩
  have q := (f.le_opNorm w).trans (mul_le_mul_of_nonneg_right h (norm_nonneg w))
  rw [one_mul, Real.norm_eq_abs] at q
  exact abs_le.mp q

private theorem onDiff {f : E →L[ℝ] ℝ} (h : ∀ w, -‖w‖ ≤ f w ∧ f w ≤ ‖w‖)
    (u v : E) : f u - f v ≤ ‖u-v‖ := by
  rw [← map_sub]
  exact (h _).2

private theorem combine {p q s t : ℝ} (hs : -1 ≤ s ∧ s ≤ 1)
    (ht : -1 ≤ t ∧ t ≤ 1) (h : 0 < p+q)
    (hp : p + 704 ≤ s*q) (hq : q + 704 ≤ t*p) : False := by
  have aux : ∀ x y : ℝ, -1 ≤ y ∧ y ≤ 1 → y*x ≤ |x| := by
    intro x y hy
    exact (le_abs_self _).trans (by
      rw [abs_mul]
      exact (mul_le_mul_of_nonneg_right (abs_le.mpr hy) (abs_nonneg x)).trans (one_mul _).le)
  have h1 := hp.trans (aux q s hs)
  have h2 := hq.trans (aux p t ht)
  rcases le_total p 0 with u|u
  · rw [abs_of_nonpos u] at h2
    linarith
  rcases le_total q 0 with v|v
  · rw [abs_of_nonpos v] at h1
    linarith
  rw [abs_of_nonneg u] at h2
  rw [abs_of_nonneg v] at h1
  linarith

variable {a b c z x y : E}

private theorem controls (h : Readings a b c z x y) :
    ∃ f g : E →L[ℝ] ℝ, f z = 3728 ∧ f a = 1 ∧ f b = 1 ∧ f c = 1 ∧
    1664 ≤ g z ∧ g a = -1 ∧ g b = 1 ∧ g c = 1 := by
  obtain ⟨f,hf,uf⟩ := expose z
  obtain ⟨g,hg,ug⟩ := expose (y-a)
  rw [map_sub] at hg
  have hg' : g y = 11901 := by linarith only [hg,h.hya,h.ha,h.hy,(ug y).2,(ug a).1]
  refine ⟨f,g,hf.trans h.hz,?_,?_,?_,?_,?_,?_,?_⟩
  · linarith only [onDiff uf z a, (uf a).2,hf,h.hza,h.hz,h.ha]
  · linarith only [onDiff uf z b, (uf b).2,hf,h.hzb,h.hz,h.hb]
  · linarith only [onDiff uf z c, (uf c).2,hf,h.hzc,h.hz,h.hc]
  · linarith only [onDiff ug y z,h.hyz,hg']
  · linarith only [hg,hg',h.hya]
  · linarith only [onDiff ug y b, (ug b).2,hg',h.hyb,h.hb]
  · linarith only [onDiff ug y c, (ug c).2,hg',h.hyc,h.hc]

private theorem high (h : Readings a b c z x y) {d e : E} (hd : ‖d‖ = 1)
    (he : ‖e‖ = 1) (hx : ‖x-d‖ = 9132) :
    ∃ l : E →L[ℝ] ℝ, l a = 1 ∧ l d = -1 ∧ (-1 ≤ l e ∧ l e ≤ 1) ∧ 1736 ≤ l z := by
  obtain ⟨l,hl,ul⟩ := expose (x-d)
  rw [map_sub] at hl
  have hx' : l x = 9131 := by linarith only [hl,hx,h.hx,hd,(ul x).2,(ul d).1]
  refine ⟨l,?_,?_,?_,?_⟩
  · linarith only [onDiff ul x a,(ul a).2,h.hxa,hx',h.ha]
  · linarith only [hl,hx,hx']
  · simpa only [he] using ul e
  · linarith only [onDiff ul x z,h.hxz,hx']

/-- The far point is outside the linear span, for every choice of norm. -/
theorem outside (h : Readings a b c z x y) (u v w : ℝ) :
    z ≠ u • a + v • b + w • c := by
  intro hz
  obtain ⟨f,g,fz,fa,fb,fc,gz,ga,gb,gc⟩ := controls h
  obtain ⟨l,la,lb,lc,lz⟩ := high h h.hb h.hc h.hxb
  obtain ⟨m,ma,mc,mb,mz⟩ := high h h.hc h.hb h.hxc
  rw [hz] at fz gz lz mz
  simp only [map_add,map_smul,smul_eq_mul,fa,fb,fc,ga,gb,gc,la,lb,ma,mc] at fz gz lz mz
  have hu : u ≤ 1032 := by linarith only [fz,gz]
  apply combine (p := v) (q := w) lc mb
  · linarith only [hu,fz]
  · linarith only [hu,lz]
  · linarith only [hu,mz]

theorem fourIndependent (h : Readings a b c z x y) :
    LinearIndependent ℝ ![a,b,c,z] := by
  apply Fintype.linearIndependent_iff.mpr
  intro k hk i
  simp [Fin.sum_univ_succ] at hk
  have zero : k 3 = 0 := by
    by_contra ne
    apply outside h (-(k 3)⁻¹ * k 0) (-(k 3)⁻¹ * k 1) (-(k 3)⁻¹ * k 2)
    apply smul_right_injective E ne
    dsimp only
    rw [smul_add,smul_add,smul_smul,smul_smul,smul_smul]
    simp only [← mul_assoc, mul_neg, mul_inv_cancel₀ ne, neg_mul, one_mul, neg_smul]
    rw [← neg_add, ← neg_add]
    rw [← add_assoc, ← add_assoc] at hk
    exact eq_neg_of_add_eq_zero_right hk
  rw [zero, zero_smul, add_zero] at hk
  obtain ⟨f,g,_,fa,fb,fc,_,ga,gb,gc⟩ := controls h
  have hh := congrArg f hk
  have gg := congrArg g hk
  simp only [map_zero,map_add,map_smul,smul_eq_mul,fa,fb,fc,ga,gb,gc] at hh gg
  have e0 : k 0 = 0 := by linarith only [hh,gg]
  have eq : k 2 = -k 1 := by linarith only [hh,gg]
  rw [e0, zero_smul, zero_add, eq, neg_smul, ← sub_eq_add_neg, ← smul_sub] at hk
  have e1 : k 1 = 0 := by
    rcases smul_eq_zero.mp hk with eq1|eq1
    · exact eq1
    · have hg := h.hbc
      rw [eq1,norm_zero] at hg
      linarith
  have e2 : k 2 = 0 := by rw [eq,e1,neg_zero]
  fin_cases i <;> assumption

theorem dimension [Module.Finite ℝ E] (h : Readings a b c z x y) :
    4 ≤ Module.finrank ℝ E := by
  simpa only [Fintype.card_fin] using (fourIndependent h).fintype_card_le_finrank

assert_no_sorry outside
assert_no_sorry fourIndependent
assert_no_sorry dimension
end ReciprocalSeamV5.FourReadings
