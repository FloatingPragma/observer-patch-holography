import Mathlib.Analysis.Calculus.LocalExtr.Rolle
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Four phase samples. The dispersion derivative, inverse logarithmic slope
F and its shape on the interval are hypotheses. The geometric calibration and
existence of a solution are separate. -/

namespace ReciprocalSeam.PhaseVolume
open Set

private theorem between {a b l r : ℝ} {f d : ℝ → ℝ}
    (hd : ∀ t ∈ Icc l r, HasDerivAt f (d t) t)
    (ha : l ≤ a) (hab : a < b) (hb : b ≤ r) (h : f a = f b) :
    ∃ c ∈ Ioo a b, d c = 0 := by
  have sub : Icc a b ⊆ Icc l r := Icc_subset_Icc ha hb
  exact exists_hasDerivAt_eq_zero hab
    (fun t ht => (hd t (sub ht)).continuousAt.continuousWithinAt) h
    (fun t ht => hd t (sub (Ioo_subset_Icc_self ht)))

/-- Two zeros of F(Ax+B)−A F(x) force the identity. Rolle gives an
interior fixed point because the derivative of F is strictly increasing. -/
theorem affine {S : Set ℝ} {F F' : ℝ → ℝ} {A B u v : ℝ}
    (pos : ∀ x ∈ S, 0 < F x) (dec : StrictAntiOn F S)
    (df : ∀ x ∈ S, HasDerivAt F (F' x) x) (inc : StrictMonoOn F' S)
    (hA : 0 < A) (huv : u < v)
    (band : ∀ x ∈ Icc u v, x ∈ S ∧ A*x+B ∈ S)
    (hu : F (A*u+B) = A*F u) (hv : F (A*v+B) = A*F v) :
    A = 1 ∧ B = 0 := by
  let z := fun x : ℝ => A*x + B
  have dz (x : ℝ) : HasDerivAt z A x := by
    simpa [z] using ((hasDerivAt_id' x).const_mul A).add_const B
  have dh : ∀ x ∈ Icc u v, HasDerivAt (fun t => F (z t) - A * F t)
      (F' (z x) * A - A * F' x) x := by
    intro x hx
    exact ((df _ (band x hx).2).comp x (dz x)).sub ((df x (band x hx).1).const_mul A)
  obtain ⟨c, hc, zero⟩ := between dh le_rfl huv le_rfl (by simp [z, hu, hv])
  have bc := band c (Ioo_subset_Icc_self hc)
  have fixed : A*c+B = c := inc.injOn bc.2 bc.1
    (mul_left_cancel₀ hA.ne' (by rw [mul_comm A (F' (A*c+B))]; exact sub_eq_zero.mp zero))
  have bv := band v (right_mem_Icc.mpr huv.le)
  have q := pos v bv.1
  have one : A = 1 := by
    rcases lt_trichotomy A 1 with h | h | h
    · have lt : A*v+B < v := by linarith only [fixed, mul_pos (sub_pos.mpr h) (sub_pos.mpr hc.2)]
      linarith only [hv, dec bv.2 bv.1 lt, mul_lt_of_lt_one_left q h]
    · exact h
    · have lt : v < A*v+B := by linarith only [fixed, mul_pos (sub_pos.mpr h) (sub_pos.mpr hc.2)]
      linarith only [hv, dec bv.1 bv.2 lt, lt_mul_of_one_lt_left q h]
  exact ⟨one, by rw [one, one_mul] at fixed; linarith⟩

/-- If the same four ordered frequencies fit two shifted and scaled
dispersion laws, the relative input and output changes are both trivial.
Here p = ψ' and 1/F is the derivative of log p. -/
theorem four {S : Set ℝ} {ψ p F F' : ℝ → ℝ} {A B C D a b c d : ℝ}
    (slope : ∀ x ∈ S, HasDerivAt ψ (p x) x) (hp : ∀ x ∈ S, 0 < p x)
    (logSlope : ∀ x ∈ S, HasDerivAt (fun y => Real.log (p y)) (1 / F x) x)
    (pos : ∀ x ∈ S, 0 < F x) (dec : StrictAntiOn F S)
    (df : ∀ x ∈ S, HasDerivAt F (F' x) x) (inc : StrictMonoOn F' S)
    (hA : 0 < A) (hC : 0 < C) (ab : a < b) (bc : b < c) (cd : c < d)
    (band : ∀ x ∈ Icc a d, x ∈ S ∧ A*x+B ∈ S)
    (ha : ψ (A*a+B) = C*ψ a+D) (hb : ψ (A*b+B) = C*ψ b+D)
    (hc : ψ (A*c+B) = C*ψ c+D) (hd : ψ (A*d+B) = C*ψ d+D) :
    A = 1 ∧ B = 0 ∧ C = 1 ∧ D = 0 := by
  let z := fun x : ℝ => A*x + B
  have dz (x : ℝ) : HasDerivAt z A x := by
    simpa [z] using ((hasDerivAt_id' x).const_mul A).add_const B
  have dg : ∀ x ∈ Icc a d, HasDerivAt (fun t => ψ (z t) - C * ψ t)
      (p (z x) * A - C * p x) x := by
    intro x hx
    exact ((slope _ (band x hx).2).comp x (dz x)).sub ((slope x (band x hx).1).const_mul C)
  obtain ⟨l, hl, zl⟩ := between dg le_rfl ab (bc.trans cd).le (by simp [z, ha, hb])
  obtain ⟨m, hm, zm⟩ := between dg ab.le bc cd.le (by simp [z, hb, hc])
  obtain ⟨n, hn, zn⟩ := between dg (ab.trans bc).le cd le_rfl (by simp [z, hc, hd])
  let ratio := fun t => Real.log (p (z t)) - Real.log (p t)
  have dl : ∀ x ∈ Icc a d, HasDerivAt ratio (1/F (z x) * A - 1/F x) x := by
    intro x hx
    exact ((logSlope _ (band x hx).2).comp x (dz x)).sub (logSlope x (band x hx).1)
  have eq {x : ℝ} (hx : x ∈ Icc a d) (h : p (z x)*A - C*p x = 0) :
      ratio x = Real.log C - Real.log A := by
    have e := congrArg Real.log (sub_eq_zero.mp h)
    rw [Real.log_mul (hp _ (band x hx).2).ne' hA.ne',
        Real.log_mul hC.ne' (hp _ (band x hx).1).ne'] at e
    unfold ratio z
    linarith only [e]
  have lm := hl.2.trans hm.1
  have mn := hm.2.trans hn.1
  have h₁ : l ∈ Icc a d := ⟨hl.1.le, (lm.trans (mn.trans hn.2)).le⟩
  have h₂ : m ∈ Icc a d := ⟨ab.le.trans hm.1.le, hm.2.le.trans cd.le⟩
  have h₃ : n ∈ Icc a d := ⟨(ab.trans (bc.trans hn.1)).le, hn.2.le⟩
  obtain ⟨u, hu, zu⟩ := between dl h₁.1 lm h₂.2 ((eq h₁ zl).trans (eq h₂ zm).symm)
  obtain ⟨v, hv, zv⟩ := between dl h₂.1 mn h₃.2 ((eq h₂ zm).trans (eq h₃ zn).symm)
  have range : Icc u v ⊆ Icc a d := Icc_subset_Icc
    (h₁.1.trans hu.1.le) (hv.2.le.trans h₃.2)
  have van {x : ℝ} (hx : x ∈ Icc u v) (h : 1/F (z x) * A - 1/F x = 0) :
      F (A*x+B) = A*F x := by
    have bx := band x (range hx)
    rw [div_mul_eq_mul_div, one_mul, sub_eq_zero] at h
    have out := (div_eq_div_iff (pos _ bx.2).ne' (pos _ bx.1).ne').mp h
    rw [one_mul] at out
    exact out.symm
  have uv := hu.2.trans hv.1
  obtain ⟨hA', hB⟩ := affine pos dec df inc hA uv (fun x hx => band x (range hx))
    (van (left_mem_Icc.mpr uv.le) zu) (van (right_mem_Icc.mpr uv.le) zv)
  have hC' : C = 1 := by
    simp [z, hA', hB] at zl
    exact mul_right_cancel₀ (hp l (band l h₁).1).ne' (by linarith)
  exact ⟨hA', hB, hC', by simp [hA', hB, hC'] at ha; linarith⟩

assert_no_sorry affine
assert_no_sorry four

end ReciprocalSeam.PhaseVolume
