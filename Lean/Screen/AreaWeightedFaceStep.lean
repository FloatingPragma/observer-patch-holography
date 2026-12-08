import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Data.Matrix.Mul
import Mathlib.Data.Real.Basic
import Mathlib.LinearAlgebra.Matrix.DotProduct
import Mathlib.Logic.Function.Iterate
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

set_option autoImplicit false

open scoped BigOperators Matrix

namespace OPH.AreaWeightedFaceStep

open Matrix

/-!
# Area-weighted face step on a trivalent face chart

WHAT IS PROVED.  Exact finite real linear algebra on every trivalent face chart
`TrivalentFaceChart O G F`: owners `O`, each with three slots, gateways `G` and
faces `F`.  Slot `k` of owner `o` sits on the face `corner o k`, and the gateway
`gate o k` separates the corners `k` and `k + 1`.  Every gateway sits at exactly
two (owner, slot) pairs and has the faces `leftFace g` and `rightFace g` on its
two sides; a joined gateway, one that carries no seam, has the same face on both
sides.  The chart carries three matrices: the slot count `T o f` (the number of
slots of `o` on `f`), the curl `C g f` (`+1` on the left face, `-1` on the right
face, zero on a joined gateway) and the area `A = diagonal (Σ_o T o f / 6)`, the
corner count of each face over six (`1` for a hexagon, `5/6` for a pentagon).

(1) Stability identity.  `18 A - 2 CᵀC = TᵀT` (`area_weighted_identity`).  The
proof sums the three-slot identity (`three_slot_identity`) over the owners: each
gateway is counted at both of its slots, which gives `2 CᵀC`
(`two_mul_curl_gram`), and the slot diagonals give `18 A`.  Hence
`xᵀCᵀCx ≤ 9 xᵀAx` for every face field `x` (`form_bound`).

(2) The face step.  For a curl `C` and face weights `a`, one step reads
`b'_f = b_f - (h / a_f) (CᵀE)_f`, then `E' = E + h C b'` (`faceStep`).  On a face
of unit weight, an elementary hexagon, the face update is the unit-weight update
`b_f - h (CᵀE)_f` (`faceUpdate_of_unit_weight`).  For nonzero weights the step
conserves `Q(E, b) = EᵀE + bᵀAb - h bᵀCᵀE` exactly (`step_conserves_form`, and
along every orbit `stepForm_iterate`).  Under `CᵀC ≤ 9A` the form dominates both
energies, `(1 - 9h²/4) EᵀE ≤ Q` and `(1 - 9h²/4) bᵀAb ≤ Q`
(`form_lower_bound`), so for positive weights and `0 < h < 2/3` the form is
positive on every nonzero pair (`form_pos_of_lt`) and every orbit keeps `EᵀE` and
`bᵀAb` at or below `Q₀ / (1 - 9h²/4)` (`step_stable`).  `chart_step_stable`
composes (1) and (2) on every chart whose faces all carry a corner.  The
tetrahedron is such a chart (`tetrahedronChart`, `tetrahedronChart_corner`), so
the hypotheses are satisfiable.

DECLARED INPUTS.  The face chart (the joining rule and the corner areas), the step
`h` and the order of the two half updates are declared instruments of the
construction.

WHAT IS NOT PROVED.  A particular sphere, its enrollment and its seed enter only
as instances of the structure; the module contains no sphere.  No light speed,
clock, continuum limit or physical identification of `E` and `b` is claimed.  The
cone of the step is the separate module `FaceStepCone`.

Axiom audit.  Every proof is exact finite real algebra; the module adds no axiom
and uses no native decision procedure.  The audit lines at the end of the file
show at most `propext`, `Classical.choice` and `Quot.sound`.
-/

noncomputable section

/-! ## The three-slot identity -/

/-- **Three-slot identity.**  For three vectors,
`3 (uuᵀ + vvᵀ + wwᵀ) - (u + v + w)(u + v + w)ᵀ` is the sum of the three
difference squares `(u - v)(u - v)ᵀ + (v - w)(v - w)ᵀ + (u - w)(u - w)ᵀ`. -/
theorem three_slot_identity {n : Type*} (u v w : n → ℝ) :
    (3 : ℝ) • (vecMulVec u u + vecMulVec v v + vecMulVec w w) -
        vecMulVec (u + v + w) (u + v + w) =
      vecMulVec (u - v) (u - v) + vecMulVec (v - w) (v - w) +
        vecMulVec (u - w) (u - w) := by
  ext i j
  simp only [Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, vecMulVec_apply,
    Pi.add_apply, Pi.sub_apply, smul_eq_mul]
  ring

/-! ## Trivalent face charts -/

/-- The mark of face `f` at the corner face `a`: `1` when they agree, else `0`. -/
def faceMark {F : Type*} [DecidableEq F] (a f : F) : ℝ :=
  if a = f then 1 else 0

theorem faceMark_mul {F : Type*} [DecidableEq F] (a f f' : F) :
    faceMark a f * faceMark a f' = if f = f' then faceMark a f else 0 := by
  unfold faceMark
  by_cases h1 : a = f <;> by_cases h2 : a = f' <;> by_cases h3 : f = f' <;>
    simp_all

theorem faceMark_nonneg {F : Type*} [DecidableEq F] (a f : F) : 0 ≤ faceMark a f := by
  unfold faceMark
  split_ifs <;> norm_num

/-- **A trivalent face chart.**  Each owner has three slots.  Slot `k` of owner
`o` sits on the face `corner o k`, and the gateway `gate o k` separates the
corners `k` and `k + 1`; every gateway sits at exactly two (owner, slot) pairs.
The faces on the two sides of a gateway are `leftFace g` and `rightFace g`; a
joined gateway, one that carries no seam, has the same face on both sides. -/
structure TrivalentFaceChart (O G F : Type*) [Fintype O] [DecidableEq G] where
  /-- The face of each slot. -/
  corner : O → Fin 3 → F
  /-- The gateway between the corners `k` and `k + 1` of an owner. -/
  gate : O → Fin 3 → G
  /-- The face on the left side of a gateway. -/
  leftFace : G → F
  /-- The face on the right side of a gateway. -/
  rightFace : G → F
  /-- The two corners beside a gateway are its two side faces, in one of the
  two orders. -/
  gate_sides : ∀ (o : O) (k : Fin 3),
    (corner o k = leftFace (gate o k) ∧ corner o (k + 1) = rightFace (gate o k)) ∨
      (corner o k = rightFace (gate o k) ∧ corner o (k + 1) = leftFace (gate o k))
  /-- Every gateway sits at exactly two (owner, slot) pairs. -/
  gate_twice : ∀ g : G,
    (Finset.univ.filter (fun p : O × Fin 3 => gate p.1 p.2 = g)).card = 2

namespace TrivalentFaceChart

variable {O G F : Type*} [Fintype O] [DecidableEq G] [DecidableEq F]
variable (χ : TrivalentFaceChart O G F)

/-- The slot count `T o f`: the number of slots of owner `o` on face `f`. -/
def slotCount : Matrix O F ℝ :=
  fun o f => ∑ k : Fin 3, faceMark (χ.corner o k) f

/-- The curl `C g f`: `+1` on the left face of `g`, `-1` on its right face, and
zero on a joined gateway. -/
def curl : Matrix G F ℝ :=
  fun g f => faceMark (χ.leftFace g) f - faceMark (χ.rightFace g) f

/-- The area of a face: its corner count over six. -/
def faceArea (f : F) : ℝ :=
  (∑ o, χ.slotCount o f) / 6

/-- The area matrix `A = diagonal (Σ_o T o f / 6)`. -/
def areaMatrix : Matrix F F ℝ :=
  Matrix.diagonal χ.faceArea

theorem slotCount_eq_card (o : O) (f : F) :
    χ.slotCount o f = ((Finset.univ.filter fun k : Fin 3 => χ.corner o k = f).card : ℝ) := by
  unfold slotCount faceMark
  rw [Finset.sum_ite, Finset.sum_const_zero, add_zero, Finset.sum_const, nsmul_eq_mul,
    mul_one]

/-- At each slot the gateway's curl column is the difference of the marks of
the two corners beside it, up to one common sign that the product removes. -/
theorem curl_gate_mul (o : O) (k : Fin 3) (f f' : F) :
    χ.curl (χ.gate o k) f * χ.curl (χ.gate o k) f' =
      (faceMark (χ.corner o k) f - faceMark (χ.corner o (k + 1)) f) *
        (faceMark (χ.corner o k) f' - faceMark (χ.corner o (k + 1)) f') := by
  rcases χ.gate_sides o k with ⟨h1, h2⟩ | ⟨h1, h2⟩
  · simp only [curl, h1, h2]
  · simp only [curl, h1, h2]
    ring

/-- Each gateway is counted at both of its slots: the sum over the slots of
the curl products is twice the curl Gram entry. -/
theorem two_mul_curl_gram [Fintype G] (f f' : F) :
    2 * ∑ g, χ.curl g f * χ.curl g f' =
      ∑ o, ∑ k : Fin 3, χ.curl (χ.gate o k) f * χ.curl (χ.gate o k) f' := by
  rw [← Fintype.sum_prod_type'
      (f := fun o k => χ.curl (χ.gate o k) f * χ.curl (χ.gate o k) f'),
    ← Finset.sum_fiberwise' Finset.univ (fun p : O × Fin 3 => χ.gate p.1 p.2)
      (fun g => χ.curl g f * χ.curl g f'),
    Finset.mul_sum]
  refine Finset.sum_congr rfl fun g _ => ?_
  rw [Finset.sum_const, χ.gate_twice g, two_nsmul, two_mul]

/-- The diagonal of the area matrix counts each slot once, three times over. -/
theorem eighteen_mul_areaMatrix (f f' : F) :
    18 * χ.areaMatrix f f' =
      ∑ o, 3 * ∑ k : Fin 3, faceMark (χ.corner o k) f * faceMark (χ.corner o k) f' := by
  simp only [faceMark_mul]
  by_cases h : f = f'
  · subst h
    simp only [areaMatrix, diagonal_apply_eq, faceArea, slotCount, if_true,
      ← Finset.mul_sum]
    ring
  · simp only [areaMatrix, diagonal_apply_ne _ h, h, if_false, Finset.sum_const_zero,
      mul_zero]

/-- **Stability identity of the area-weighted chart.**  `18 A - 2 CᵀC = TᵀT`. -/
theorem area_weighted_identity [Fintype G] :
    (18 : ℝ) • χ.areaMatrix - (2 : ℝ) • (χ.curlᵀ * χ.curl) =
      χ.slotCountᵀ * χ.slotCount := by
  ext f f'
  have hA := χ.eighteen_mul_areaMatrix f f'
  have hC := χ.two_mul_curl_gram f f'
  simp only [Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul, Matrix.mul_apply,
    Matrix.transpose_apply]
  rw [hA, hC]
  simp only [curl_gate_mul, slotCount]
  rw [← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun o _ => ?_
  have e0 : (0 : Fin 3) + 1 = 1 := rfl
  have e1 : (1 : Fin 3) + 1 = 2 := rfl
  have e2 : (2 : Fin 3) + 1 = 0 := rfl
  simp only [Fin.sum_univ_three, e0, e1, e2]
  ring

/-- **Courant bound of the chart.**  `xᵀCᵀCx ≤ 9 xᵀAx` for every face field. -/
theorem form_bound [Fintype G] [Fintype F] (x : F → ℝ) :
    x ⬝ᵥ ((χ.curlᵀ * χ.curl) *ᵥ x) ≤ 9 * (x ⬝ᵥ (χ.areaMatrix *ᵥ x)) := by
  have hT : x ⬝ᵥ ((χ.slotCountᵀ * χ.slotCount) *ᵥ x) =
      (χ.slotCount *ᵥ x) ⬝ᵥ (χ.slotCount *ᵥ x) := by
    rw [← Matrix.mulVec_mulVec, Matrix.dotProduct_mulVec, Matrix.vecMul_transpose]
  have hnn : 0 ≤ (χ.slotCount *ᵥ x) ⬝ᵥ (χ.slotCount *ᵥ x) :=
    Finset.sum_nonneg fun i _ => mul_self_nonneg _
  rw [← χ.area_weighted_identity, Matrix.sub_mulVec, Matrix.smul_mulVec,
    Matrix.smul_mulVec, dotProduct_sub, dotProduct_smul, dotProduct_smul,
    smul_eq_mul, smul_eq_mul] at hT
  linarith

/-- `‖C x‖² = xᵀCᵀCx`. -/
theorem curl_norm_eq [Fintype G] [Fintype F] (x : F → ℝ) :
    (χ.curl *ᵥ x) ⬝ᵥ (χ.curl *ᵥ x) = x ⬝ᵥ ((χ.curlᵀ * χ.curl) *ᵥ x) := by
  rw [← Matrix.mulVec_mulVec, Matrix.dotProduct_mulVec x χ.curlᵀ,
    Matrix.vecMul_transpose]

/-- A face that carries a corner has positive area. -/
theorem faceArea_pos (f : F) (hf : ∃ (o : O) (k : Fin 3), χ.corner o k = f) :
    0 < χ.faceArea f := by
  obtain ⟨o, k, hk⟩ := hf
  have hslot : ∀ o', 0 ≤ χ.slotCount o' f := fun o' =>
    Finset.sum_nonneg fun k' _ => faceMark_nonneg _ _
  have hone : 1 ≤ χ.slotCount o f := by
    have hk1 : faceMark (χ.corner o k) f = 1 := by simp [faceMark, hk]
    calc (1 : ℝ) = faceMark (χ.corner o k) f := hk1.symm
      _ ≤ χ.slotCount o f :=
        Finset.single_le_sum (fun k' _ => faceMark_nonneg (χ.corner o k') f)
          (Finset.mem_univ k)
  have hsum : χ.slotCount o f ≤ ∑ o', χ.slotCount o' f :=
    Finset.single_le_sum (fun o' _ => hslot o') (Finset.mem_univ o)
  unfold faceArea
  have : (0 : ℝ) < ∑ o', χ.slotCount o' f := by linarith
  exact div_pos this (by norm_num)

end TrivalentFaceChart

/-- **Nonvacuity witness.**  The tetrahedron as a trivalent face chart: four
owners, six gateways and four triangular faces, with face `f` opposite owner `f`.
The corners of each owner are listed in increasing order, and each gateway
carries its smaller side face on the left. -/
def tetrahedronChart : TrivalentFaceChart (Fin 4) (Fin 6) (Fin 4) where
  corner := ![![1, 2, 3], ![0, 2, 3], ![0, 1, 3], ![0, 1, 2]]
  gate := ![![2, 0, 1], ![4, 0, 3], ![5, 1, 3], ![5, 2, 4]]
  leftFace := ![2, 1, 1, 0, 0, 0]
  rightFace := ![3, 3, 2, 3, 2, 1]
  gate_sides := by decide
  gate_twice := by decide

/-- Every face of the tetrahedron carries a corner. -/
theorem tetrahedronChart_corner (f : Fin 4) :
    ∃ (o : Fin 4) (k : Fin 3), tetrahedronChart.corner o k = f := by
  fin_cases f
  · exact ⟨1, 0, rfl⟩
  · exact ⟨0, 0, rfl⟩
  · exact ⟨0, 1, rfl⟩
  · exact ⟨0, 2, rfl⟩

/-! ## The face step and its conserved form -/

section Step

variable {G F : Type*} [Fintype G] [Fintype F] [DecidableEq F]

/-- The face half of a step: `b'_f = b_f - (h / a_f) (CᵀE)_f`. -/
def faceUpdate (C : Matrix G F ℝ) (a : F → ℝ) (h : ℝ) (E : G → ℝ) (b : F → ℝ) :
    F → ℝ :=
  fun f => b f - h / a f * (Cᵀ *ᵥ E) f

/-- **One face step.**  The face update, then `E' = E + h C b'`. -/
def faceStep (C : Matrix G F ℝ) (a : F → ℝ) (h : ℝ)
    (s : (G → ℝ) × (F → ℝ)) : (G → ℝ) × (F → ℝ) :=
  (s.1 + h • (C *ᵥ faceUpdate C a h s.1 s.2), faceUpdate C a h s.1 s.2)

/-- **The conserved form** `Q(E, b) = EᵀE + bᵀAb - h bᵀCᵀE`, with
`A = diagonal a`. -/
def stepForm (C : Matrix G F ℝ) (a : F → ℝ) (h : ℝ) (s : (G → ℝ) × (F → ℝ)) : ℝ :=
  s.1 ⬝ᵥ s.1 + s.2 ⬝ᵥ (diagonal a *ᵥ s.2) - h * (s.2 ⬝ᵥ (Cᵀ *ᵥ s.1))

omit [Fintype F] [DecidableEq F] in
/-- On a face of unit weight, an elementary hexagon, the area-weighted update is
the unit-weight update `b_f - h (CᵀE)_f`. -/
theorem faceUpdate_of_unit_weight (C : Matrix G F ℝ) (a : F → ℝ) (h : ℝ)
    (E : G → ℝ) (b : F → ℝ) (f : F) (hf : a f = 1) :
    faceUpdate C a h E b f = b f - h * (Cᵀ *ᵥ E) f := by
  simp [faceUpdate, hf]

theorem dot_self_nonneg {ι : Type*} [Fintype ι] (x : ι → ℝ) : 0 ≤ x ⬝ᵥ x :=
  Finset.sum_nonneg fun i _ => mul_self_nonneg (x i)

/-- **The step conserves the form.**  For nonzero face weights,
`Q(E', b') = Q(E, b)`. -/
theorem step_conserves_form (C : Matrix G F ℝ) (a : F → ℝ) (h : ℝ)
    (ha : ∀ f, a f ≠ 0) (s : (G → ℝ) × (F → ℝ)) :
    stepForm C a h (faceStep C a h s) = stepForm C a h s := by
  obtain ⟨E, b⟩ := s
  simp only [stepForm, faceStep]
  set b' := faceUpdate C a h E b with hb'
  set c := Cᵀ *ᵥ E with hc
  set v := C *ᵥ b' with hv
  have hface : ∀ f, a f * b' f = a f * b f - h * c f := by
    intro f
    simp only [hb', hc, faceUpdate]
    field_simp [ha f]
  have hdiag : ∀ x : F → ℝ, x ⬝ᵥ (diagonal a *ᵥ x) = ∑ f, x f * (a f * x f) := by
    intro x
    simp only [dotProduct, mulVec_diagonal]
  have hEv : E ⬝ᵥ v = b' ⬝ᵥ c := by
    rw [hv, Matrix.dotProduct_mulVec, ← Matrix.mulVec_transpose, dotProduct_comm]
  have hvE : v ⬝ᵥ E = b' ⬝ᵥ c := by rw [dotProduct_comm, hEv]
  have hb'C : ∀ w : G → ℝ, b' ⬝ᵥ (Cᵀ *ᵥ w) = v ⬝ᵥ w := by
    intro w
    rw [Matrix.dotProduct_mulVec, Matrix.vecMul_transpose]
  have hsum : ∑ f, b' f * (a f * b' f) =
      ∑ f, b f * (a f * b f) - h * (b ⬝ᵥ c) - h * (b' ⬝ᵥ c) := by
    simp only [dotProduct, Finset.mul_sum, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun f _ => ?_
    linear_combination (b' f + b f) * hface f
  have e1 : (E + h • v) ⬝ᵥ (E + h • v) =
      E ⬝ᵥ E + 2 * h * (b' ⬝ᵥ c) + h ^ 2 * (v ⬝ᵥ v) := by
    simp only [add_dotProduct, dotProduct_add, smul_dotProduct, dotProduct_smul,
      smul_eq_mul, hEv, hvE]
    ring
  have e2 : b' ⬝ᵥ (Cᵀ *ᵥ (E + h • v)) = b' ⬝ᵥ c + h * (v ⬝ᵥ v) := by
    rw [hb'C, dotProduct_add, dotProduct_smul, smul_eq_mul, hvE]
  rw [hdiag, hdiag, e1, e2, hsum]
  ring

/-- The form is constant along every orbit of the step. -/
theorem stepForm_iterate (C : Matrix G F ℝ) (a : F → ℝ) (h : ℝ)
    (ha : ∀ f, a f ≠ 0) (s : (G → ℝ) × (F → ℝ)) (n : ℕ) :
    stepForm C a h ((faceStep C a h)^[n] s) = stepForm C a h s := by
  induction n with
  | zero => rfl
  | succ m ih =>
    rw [Function.iterate_succ_apply', step_conserves_form C a h ha, ih]

/-- **The form dominates both energies.**  Under the Courant bound
`‖C x‖² ≤ 9 xᵀAx`, `(1 - 9h²/4) EᵀE ≤ Q` and `(1 - 9h²/4) bᵀAb ≤ Q`, for every
step `h`. -/
theorem form_lower_bound (C : Matrix G F ℝ) (a : F → ℝ) (h : ℝ)
    (hC : ∀ x : F → ℝ, (C *ᵥ x) ⬝ᵥ (C *ᵥ x) ≤ 9 * (x ⬝ᵥ (diagonal a *ᵥ x)))
    (s : (G → ℝ) × (F → ℝ)) :
    (1 - 9 * h ^ 2 / 4) * (s.1 ⬝ᵥ s.1) ≤ stepForm C a h s ∧
      (1 - 9 * h ^ 2 / 4) * (s.2 ⬝ᵥ (diagonal a *ᵥ s.2)) ≤ stepForm C a h s := by
  obtain ⟨E, b⟩ := s
  simp only [stepForm]
  set w := C *ᵥ b with hw
  have hx : b ⬝ᵥ (Cᵀ *ᵥ E) = E ⬝ᵥ w := by
    rw [Matrix.dotProduct_mulVec, Matrix.vecMul_transpose, dotProduct_comm]
  have hCb := hC b
  rw [← hw] at hCb
  have hsq1 := dot_self_nonneg (E - (h / 2) • w)
  have hsq2 := dot_self_nonneg ((9 * h) • E - (2 : ℝ) • w)
  have hwE : w ⬝ᵥ E = E ⬝ᵥ w := dotProduct_comm _ _
  simp only [dotProduct_sub, sub_dotProduct, dotProduct_smul, smul_dotProduct,
    smul_eq_mul, hwE] at hsq1 hsq2
  rw [hx]
  constructor
  · nlinarith
  · nlinarith

/-- **Positivity of the form.**  For positive face weights, the Courant bound
and `0 < h < 2/3`, `Q` is positive on every nonzero pair. -/
theorem form_pos_of_lt (C : Matrix G F ℝ) (a : F → ℝ) (h : ℝ)
    (hC : ∀ x : F → ℝ, (C *ᵥ x) ⬝ᵥ (C *ᵥ x) ≤ 9 * (x ⬝ᵥ (diagonal a *ᵥ x)))
    (ha : ∀ f, 0 < a f) (h0 : 0 < h) (h1 : h < 2 / 3)
    (s : (G → ℝ) × (F → ℝ)) (hs : s ≠ 0) :
    0 < stepForm C a h s := by
  have hmargin : 0 < 1 - 9 * h ^ 2 / 4 := by nlinarith
  obtain ⟨hE, hb⟩ := form_lower_bound C a h hC s
  obtain ⟨E, b⟩ := s
  by_cases hE0 : E = 0
  · have hb0 : b ≠ 0 := by
      intro hb0
      exact hs (by rw [hE0, hb0]; rfl)
    obtain ⟨f, hf⟩ := Function.ne_iff.mp hb0
    have hterm : ∀ f', 0 ≤ b f' * (a f' * b f') := fun f' => by
      rw [mul_left_comm]
      exact mul_nonneg (ha f').le (mul_self_nonneg _)
    have hpos : 0 < b ⬝ᵥ (diagonal a *ᵥ b) := by
      simp only [dotProduct, mulVec_diagonal]
      have hf' : 0 < b f * (a f * b f) := by
        rw [mul_left_comm]
        exact mul_pos (ha f) (mul_self_pos.mpr hf)
      exact lt_of_lt_of_le hf'
        (Finset.single_le_sum (fun f' _ => hterm f') (Finset.mem_univ f))
    have := mul_pos hmargin hpos
    simp only at hb
    linarith
  · have hpos : 0 < E ⬝ᵥ E := by
      obtain ⟨g, hg⟩ := Function.ne_iff.mp hE0
      have hg' : 0 < E g * E g := mul_self_pos.mpr hg
      exact lt_of_lt_of_le hg'
        (Finset.single_le_sum (fun g' _ => mul_self_nonneg (E g')) (Finset.mem_univ g))
    have := mul_pos hmargin hpos
    simp only at hE
    linarith

/-- **Stability of the step.**  For positive face weights, the Courant bound and
`0 < h < 2/3`, every orbit keeps `EᵀE` and `bᵀAb` at or below
`Q₀ / (1 - 9h²/4)`, with `Q₀` the form of the initial pair. -/
theorem step_stable (C : Matrix G F ℝ) (a : F → ℝ) (h : ℝ)
    (hC : ∀ x : F → ℝ, (C *ᵥ x) ⬝ᵥ (C *ᵥ x) ≤ 9 * (x ⬝ᵥ (diagonal a *ᵥ x)))
    (ha : ∀ f, 0 < a f) (h0 : 0 < h) (h1 : h < 2 / 3)
    (s : (G → ℝ) × (F → ℝ)) (n : ℕ) :
    ((faceStep C a h)^[n] s).1 ⬝ᵥ ((faceStep C a h)^[n] s).1 ≤
        stepForm C a h s / (1 - 9 * h ^ 2 / 4) ∧
      ((faceStep C a h)^[n] s).2 ⬝ᵥ (diagonal a *ᵥ ((faceStep C a h)^[n] s).2) ≤
        stepForm C a h s / (1 - 9 * h ^ 2 / 4) := by
  have hmargin : 0 < 1 - 9 * h ^ 2 / 4 := by nlinarith
  have hQ := stepForm_iterate C a h (fun f => (ha f).ne') s n
  obtain ⟨hE, hb⟩ := form_lower_bound C a h hC ((faceStep C a h)^[n] s)
  rw [hQ] at hE hb
  constructor
  · rw [le_div_iff₀ hmargin]
    linarith
  · rw [le_div_iff₀ hmargin]
    linarith

end Step

/-- **Stability on every trivalent face chart.**  On a chart whose faces all
carry a corner, the area-weighted step with `0 < h < 2/3` keeps `EᵀE` and
`bᵀAb` of every orbit at or below `Q₀ / (1 - 9h²/4)`. -/
theorem chart_step_stable {O G F : Type*} [Fintype O] [Fintype G] [Fintype F]
    [DecidableEq G] [DecidableEq F] (χ : TrivalentFaceChart O G F)
    (hcorner : ∀ f : F, ∃ (o : O) (k : Fin 3), χ.corner o k = f)
    (h : ℝ) (h0 : 0 < h) (h1 : h < 2 / 3) (s : (G → ℝ) × (F → ℝ)) (n : ℕ) :
    ((faceStep χ.curl χ.faceArea h)^[n] s).1 ⬝ᵥ ((faceStep χ.curl χ.faceArea h)^[n] s).1 ≤
        stepForm χ.curl χ.faceArea h s / (1 - 9 * h ^ 2 / 4) ∧
      ((faceStep χ.curl χ.faceArea h)^[n] s).2 ⬝ᵥ
          (diagonal χ.faceArea *ᵥ ((faceStep χ.curl χ.faceArea h)^[n] s).2) ≤
        stepForm χ.curl χ.faceArea h s / (1 - 9 * h ^ 2 / 4) := by
  refine step_stable χ.curl χ.faceArea h (fun x => ?_)
    (fun f => χ.faceArea_pos f (hcorner f)) h0 h1 s n
  rw [χ.curl_norm_eq x]
  exact χ.form_bound x

end

#print axioms OPH.AreaWeightedFaceStep.three_slot_identity
#print axioms OPH.AreaWeightedFaceStep.faceMark_mul
#print axioms OPH.AreaWeightedFaceStep.faceMark_nonneg
#print axioms OPH.AreaWeightedFaceStep.TrivalentFaceChart.slotCount_eq_card
#print axioms OPH.AreaWeightedFaceStep.TrivalentFaceChart.curl_gate_mul
#print axioms OPH.AreaWeightedFaceStep.TrivalentFaceChart.two_mul_curl_gram
#print axioms OPH.AreaWeightedFaceStep.TrivalentFaceChart.eighteen_mul_areaMatrix
#print axioms OPH.AreaWeightedFaceStep.TrivalentFaceChart.area_weighted_identity
#print axioms OPH.AreaWeightedFaceStep.TrivalentFaceChart.form_bound
#print axioms OPH.AreaWeightedFaceStep.TrivalentFaceChart.curl_norm_eq
#print axioms OPH.AreaWeightedFaceStep.TrivalentFaceChart.faceArea_pos
#print axioms OPH.AreaWeightedFaceStep.tetrahedronChart
#print axioms OPH.AreaWeightedFaceStep.tetrahedronChart_corner
#print axioms OPH.AreaWeightedFaceStep.faceUpdate_of_unit_weight
#print axioms OPH.AreaWeightedFaceStep.dot_self_nonneg
#print axioms OPH.AreaWeightedFaceStep.step_conserves_form
#print axioms OPH.AreaWeightedFaceStep.stepForm_iterate
#print axioms OPH.AreaWeightedFaceStep.form_lower_bound
#print axioms OPH.AreaWeightedFaceStep.form_pos_of_lt
#print axioms OPH.AreaWeightedFaceStep.step_stable
#print axioms OPH.AreaWeightedFaceStep.chart_step_stable

end OPH.AreaWeightedFaceStep
