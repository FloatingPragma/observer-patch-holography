import Mathlib.Analysis.Normed.Module.HahnBanach
import Mathlib.LinearAlgebra.Dimension.Finite
import Mathlib.Data.Fin.VecNotation
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Four readings: counts that need four dimensions

Promoted from the archive (`model/archived_laws/unison/proofs/receivers/FourReadings.lean`,
namespace `Proofs.FourReadings`).  The archived file proves the statement for one set of numbers
(`‖z‖ = 3728`, `‖x‖ = 9131`, `‖y‖ = 11901` and the distances that go with them); here the same
proof is carried out for the hypotheses of the paper, with the numbers replaced by the inequality
`‖z‖ < 2 (‖x‖ - ‖x - z‖) + (‖y‖ - ‖y - z‖)`.

WHAT IS READ.  Counts that are distances between points of one real normed space `E`, one point per
home.  The observer is at the origin, `a`, `b`, `c` are its three neighbours (the paper's
`a₀, a₁, a₂`), `z` is a far receiver, and `x`, `y` are two further homes.

WHAT IS ASSUMED (`Readings`).  `‖a‖ = ‖b‖ = ‖c‖ = 1`, `‖b - c‖ = 2`; `‖z - a‖ = ‖z - b‖ = ‖z - c‖ =
‖z‖ - 1`; `‖x - a‖ = ‖x‖ - 1`, `‖x - b‖ = ‖x - c‖ = ‖x‖ + 1`; `‖y - a‖ = ‖y‖ + 1`,
`‖y - b‖ = ‖y - c‖ = ‖y‖ - 1`; and `‖z‖ < 2 (‖x‖ - ‖x - z‖) + (‖y‖ - ‖y - z‖)`.

WHAT IS PROVED (Theorem "Four readings" of the executable paper).
* `outside`: `z` is not in the span of `a`, `b`, `c`, for every norm.
* `fourIndependent`: `a`, `b`, `c`, `z` are linearly independent.
* `dimension`: a finite-dimensional space that holds these readings has dimension at least four.

The proof uses Hahn–Banach (`exists_dual_vector''`) for the norming functionals.  The Lean
statement reads the counts only through the norms of the hypotheses; it does not model contacts,
and it does not prove the paper's closing remark that four coordinates are enough.
-/

namespace OPH.FourReadings

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

/-- The readings of the theorem: an observer at the origin, its neighbours `a`, `b`, `c`, a far
receiver `z` and two further homes `x` and `y`. -/
structure Readings (a b c z x y : E) : Prop where
  ha : ‖a‖ = 1
  hb : ‖b‖ = 1
  hc : ‖c‖ = 1
  hbc : ‖b - c‖ = 2
  hza : ‖z - a‖ = ‖z‖ - 1
  hzb : ‖z - b‖ = ‖z‖ - 1
  hzc : ‖z - c‖ = ‖z‖ - 1
  hxa : ‖x - a‖ = ‖x‖ - 1
  hxb : ‖x - b‖ = ‖x‖ + 1
  hxc : ‖x - c‖ = ‖x‖ + 1
  hya : ‖y - a‖ = ‖y‖ + 1
  hyb : ‖y - b‖ = ‖y‖ - 1
  hyc : ‖y - c‖ = ‖y‖ - 1
  gap : ‖z‖ < 2 * (‖x‖ - ‖x - z‖) + (‖y‖ - ‖y - z‖)

/-- A norming functional: `f v = ‖v‖` and `|f w| ≤ ‖w‖` (Hahn–Banach). -/
private theorem expose (v : E) : ∃ f : E →L[ℝ] ℝ, f v = ‖v‖ ∧
    ∀ w, -‖w‖ ≤ f w ∧ f w ≤ ‖w‖ := by
  obtain ⟨f, h, e⟩ := exists_dual_vector'' ℝ v
  refine ⟨f, e, fun w => ?_⟩
  have q := (f.le_opNorm w).trans (mul_le_mul_of_nonneg_right h (norm_nonneg w))
  rw [one_mul, Real.norm_eq_abs] at q
  exact abs_le.mp q

/-- A functional bounded by the norm changes by at most the distance between two points. -/
private theorem onDiff {f : E →L[ℝ] ℝ} (h : ∀ w, -‖w‖ ≤ f w ∧ f w ≤ ‖w‖)
    (u v : E) : f u - f v ≤ ‖u - v‖ := by
  rw [← map_sub]
  exact (h _).2

/-- Two numbers `p` and `q` with a positive sum cannot both lie at least `K > 0` below a multiple of
the other, `p + K ≤ s q` and `q + K ≤ t p`, with factors `s` and `t` of size at most one. -/
private theorem combine {p q s t K : ℝ} (hK : 0 < K) (hs : -1 ≤ s ∧ s ≤ 1)
    (ht : -1 ≤ t ∧ t ≤ 1) (h : 0 < p + q)
    (hp : p + K ≤ s * q) (hq : q + K ≤ t * p) : False := by
  have aux : ∀ x y : ℝ, -1 ≤ y ∧ y ≤ 1 → y * x ≤ |x| := by
    intro x y hy
    exact (le_abs_self _).trans (by
      rw [abs_mul]
      exact (mul_le_mul_of_nonneg_right (abs_le.mpr hy) (abs_nonneg x)).trans (one_mul _).le)
  have h1 := hp.trans (aux q s hs)
  have h2 := hq.trans (aux p t ht)
  rcases le_total p 0 with u | u
  · rw [abs_of_nonpos u] at h2
    linarith
  rcases le_total q 0 with v | v
  · rw [abs_of_nonpos v] at h1
    linarith
  rw [abs_of_nonneg u] at h2
  rw [abs_of_nonneg v] at h1
  linarith

variable {a b c z x y : E}

/-- The functionals `f` (norming `z`) and `g` (norming `y - a`): `f` is one on the three
neighbours, `g` is minus one on `a` and one on `b` and `c`, and `g z ≥ ‖y‖ - ‖y - z‖`. -/
private theorem controls (h : Readings a b c z x y) :
    ∃ f g : E →L[ℝ] ℝ, f z = ‖z‖ ∧ f a = 1 ∧ f b = 1 ∧ f c = 1 ∧
    ‖y‖ - ‖y - z‖ ≤ g z ∧ g a = -1 ∧ g b = 1 ∧ g c = 1 := by
  obtain ⟨f, hf, uf⟩ := expose z
  obtain ⟨g, hg, ug⟩ := expose (y - a)
  rw [map_sub] at hg
  have hg' : g y = ‖y‖ := by linarith only [hg, h.hya, h.ha, (ug y).2, (ug a).1]
  refine ⟨f, g, hf, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · linarith only [onDiff uf z a, (uf a).2, hf, h.hza, h.ha]
  · linarith only [onDiff uf z b, (uf b).2, hf, h.hzb, h.hb]
  · linarith only [onDiff uf z c, (uf c).2, hf, h.hzc, h.hc]
  · linarith only [onDiff ug y z, hg']
  · linarith only [hg, hg', h.hya]
  · linarith only [onDiff ug y b, (ug b).2, hg', h.hyb, h.hb]
  · linarith only [onDiff ug y c, (ug c).2, hg', h.hyc, h.hc]

/-- The functional norming `x - d` for a neighbour `d` far from `x`: it is one on `a`, minus one on
`d`, at most one in size on the unit vector `e`, and at least `‖x‖ - ‖x - z‖` on `z`. -/
private theorem high (h : Readings a b c z x y) {d e : E} (hd : ‖d‖ = 1)
    (he : ‖e‖ = 1) (hx : ‖x - d‖ = ‖x‖ + 1) :
    ∃ l : E →L[ℝ] ℝ, l a = 1 ∧ l d = -1 ∧ (-1 ≤ l e ∧ l e ≤ 1) ∧ ‖x‖ - ‖x - z‖ ≤ l z := by
  obtain ⟨l, hl, ul⟩ := expose (x - d)
  rw [map_sub] at hl
  have hx' : l x = ‖x‖ := by linarith only [hl, hx, hd, (ul x).2, (ul d).1]
  refine ⟨l, ?_, ?_, ?_, ?_⟩
  · linarith only [onDiff ul x a, (ul a).2, h.hxa, hx', h.ha]
  · linarith only [hl, hx, hx']
  · simpa only [he] using ul e
  · linarith only [onDiff ul x z, hx']

/-- **The far receiver is outside the span of the neighbours**, for every norm. -/
theorem outside (h : Readings a b c z x y) (u v w : ℝ) :
    z ≠ u • a + v • b + w • c := by
  intro hz
  have tri : ‖x‖ - ‖x - z‖ ≤ ‖z‖ := by
    have := norm_sub_norm_le x z
    have := norm_sub_rev x z
    linarith [norm_sub_norm_le x (x - z), show x - (x - z) = z by abel]
  obtain ⟨f, g, fz, fa, fb, fc, gz, ga, gb, gc⟩ := controls h
  obtain ⟨l, la, lb, lc, lz⟩ := high h h.hb h.hc h.hxb
  obtain ⟨m, ma, mc, mb, mz⟩ := high h h.hc h.hb h.hxc
  have gap := h.gap
  rw [hz] at fz gz lz mz
  simp only [map_add, map_smul, smul_eq_mul, fa, fb, fc, ga, gb, gc, la, lb, ma, mc] at fz gz lz mz
  rw [← hz] at fz gz lz mz
  have hu : 2 * u ≤ ‖z‖ - (‖y‖ - ‖y - z‖) := by linarith only [fz, gz]
  apply combine (p := v) (q := w) (K := (‖x‖ - ‖x - z‖) - (‖z‖ - (‖y‖ - ‖y - z‖)) / 2)
    (by linarith only [gap]) lc mb
  · linarith only [hu, fz, gap, tri]
  · linarith only [hu, lz]
  · linarith only [hu, mz]

/-- **Four readings.**  Under the readings, `a`, `b`, `c` and `z` are linearly independent. -/
theorem fourIndependent (h : Readings a b c z x y) :
    LinearIndependent ℝ ![a, b, c, z] := by
  apply Fintype.linearIndependent_iff.mpr
  intro k hk i
  simp [Fin.sum_univ_succ] at hk
  have zero : k 3 = 0 := by
    by_contra ne
    apply outside h (-(k 3)⁻¹ * k 0) (-(k 3)⁻¹ * k 1) (-(k 3)⁻¹ * k 2)
    apply smul_right_injective E ne
    dsimp only
    rw [smul_add, smul_add, smul_smul, smul_smul, smul_smul]
    simp only [← mul_assoc, mul_neg, mul_inv_cancel₀ ne, neg_mul, one_mul, neg_smul]
    rw [← neg_add, ← neg_add]
    rw [← add_assoc, ← add_assoc] at hk
    exact eq_neg_of_add_eq_zero_right hk
  rw [zero, zero_smul, add_zero] at hk
  obtain ⟨f, g, _, fa, fb, fc, _, ga, gb, gc⟩ := controls h
  have hh := congrArg f hk
  have gg := congrArg g hk
  simp only [map_zero, map_add, map_smul, smul_eq_mul, fa, fb, fc, ga, gb, gc] at hh gg
  have e0 : k 0 = 0 := by linarith only [hh, gg]
  have eq : k 2 = -k 1 := by linarith only [hh, gg]
  rw [e0, zero_smul, zero_add, eq, neg_smul, ← sub_eq_add_neg, ← smul_sub] at hk
  have e1 : k 1 = 0 := by
    rcases smul_eq_zero.mp hk with eq1 | eq1
    · exact eq1
    · have hg := h.hbc
      rw [eq1, norm_zero] at hg
      linarith
  have e2 : k 2 = 0 := by rw [eq, e1, neg_zero]
  fin_cases i <;> assumption

/-- **The space has at least four dimensions.**  A finite-dimensional real normed space whose
distances give the readings has dimension at least four. -/
theorem dimension [Module.Finite ℝ E] (h : Readings a b c z x y) :
    4 ≤ Module.finrank ℝ E := by
  simpa only [Fintype.card_fin] using (fourIndependent h).fintype_card_le_finrank

end OPH.FourReadings

assert_no_sorry OPH.FourReadings.outside
assert_no_sorry OPH.FourReadings.fourIndependent
assert_no_sorry OPH.FourReadings.dimension

#print axioms OPH.FourReadings.outside
#print axioms OPH.FourReadings.fourIndependent
#print axioms OPH.FourReadings.dimension
