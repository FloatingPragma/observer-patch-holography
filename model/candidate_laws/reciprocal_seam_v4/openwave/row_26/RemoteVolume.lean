import Mathlib.Analysis.Calculus.FDeriv.Comp
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-! First variations on a common preparation family. The four cosine dials
of joined_probes give one instance. A geometric interpretation of any
readout, differentiability and the entropy slope are separate premises.
Fixed volume here means the full kernel of the volume differential. -/

namespace ReciprocalSeam.RemoteVolume

variable {E F : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    [NormedAddCommGroup F] [NormedSpace ℝ F]

/-- If both reconstructions use only R, an invisible direction is already
fixed-volume. Its unresolved entropy change must vanish. -/
theorem blind {R : E → F} {A V : F → ℝ} {p : E} {η : ℝ}
    {r : E →L[ℝ] F} {a v : F →L[ℝ] ℝ} {s z : E →L[ℝ] ℝ}
    (hr : HasFDerivAt R r p) (ha : HasFDerivAt A a (R p))
    (hv : HasFDerivAt V v (R p)) (entropy : ∀ x, s x = -z x)
    (balance : ∀ x, fderiv ℝ (V ∘ R) p x = 0 →
      s x + η * fderiv ℝ (A ∘ R) p x = 0)
    (x : E) (hx : r x = 0) : z x = 0 := by
  rw [(hv.comp p hr).fderiv, (ha.comp p hr).fderiv] at balance
  have h := balance x (by simp [hx])
  simpa [entropy, hx] using h

/-- Exact first-order test. A flat volume requires zero residual everywhere.
Otherwise one nonzero volume response fixes the multiplier. -/
theorem fixed_iff (a v z : E →L[ℝ] ℝ) (η : ℝ) :
    (∀ x, v x = 0 → η * a x = z x) ↔
      ∃ c : ℝ, ∀ x, η * a x - z x = c * v x := by
  constructor
  · intro h
    by_cases flat : ∀ x, v x = 0
    · exact ⟨0, fun x => by rw [h x (flat x), sub_self, zero_mul]⟩
    obtain ⟨y, hy⟩ := not_forall.mp flat
    refine ⟨(η * a y - z y) / v y, fun x => ?_⟩
    have eq := h (v y • x - v x • y) (by simp [mul_comm])
    simp only [map_sub, map_smul, smul_eq_mul] at eq
    rw [div_mul_eq_mul_div, eq_div_iff hy]
    linear_combination eq
  · rintro ⟨c, h⟩ x hx
    exact sub_eq_zero.mp (by rw [h, hx, mul_zero])

/-- For four spanning dial directions, use one as a volume pivot. The
pivot's own equation is automatic, leaving three compensated checks. -/
theorem four (a v z : E →L[ℝ] ℝ) (η : ℝ) (b : Fin 4 → E)
    (span : ∀ x, ∃ u : Fin 4 → ℝ, x = ∑ i, u i • b i)
    (j : Fin 4) (pivot : v (b j) ≠ 0) :
    (∀ x, v x = 0 → η * a x = z x) ↔
    ∀ i, η * a (v (b j) • b i - v (b i) • b j) =
      z (v (b j) • b i - v (b i) • b j) := by
  constructor
  · exact fun h i => h _ (by simp [mul_comm])
  intro h
  let w : E →L[ℝ] ℝ := η • a - z
  have hb (i : Fin 4) : v (b j) * w (b i) = v (b i) * w (b j) := by
    have hz : w (v (b j) • b i - v (b i) • b j) = 0 := by
      simpa [w, sub_eq_zero] using h i
    simpa [sub_eq_zero] using hz
  have allx (x : E) : v (b j) * w x = v x * w (b j) := by
    obtain ⟨u, rfl⟩ := span x
    simp only [map_sum, map_smul, smul_eq_mul, Finset.mul_sum, Finset.sum_mul]
    exact Finset.sum_congr rfl fun i _ => by linear_combination u i * hb i
  intro x hx
  have hzero := (mul_eq_zero.mp ((allx x).trans (by rw [hx, zero_mul]))).resolve_left pivot
  simpa [w, sub_eq_zero] using hzero

assert_no_sorry blind
assert_no_sorry fixed_iff
assert_no_sorry four
#print axioms four

end ReciprocalSeam.RemoteVolume
