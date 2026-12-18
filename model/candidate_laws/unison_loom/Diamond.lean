import Mathlib.LinearAlgebra.Dimension.Finite
import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Four events, with every nontrivial subset isolated on each side
of a time cut, cannot have their exact light-cone order in a plane.
The observations and identification of incomparability with spacelike
separation are inputs. No common rate is assumed. -/

namespace Loom.Diamond
open Finset
structure Event where
  t : ℝ
  x : ℝ
  y : ℝ

def norm (p : Event) := p.x^2 + p.y^2 - p.t^2

def gap (p z : Event) := (p.x - z.x)^2 + (p.y - z.y)^2 - (p.t - z.t)^2

def panel (p : Fin 4 → Event) (cut : ℝ) : Prop :=
  ∀ S : Fin 4 → Prop, (∃ i, S i) → (∃ i, ¬S i) →
    ∃ a b : Event, a.t ≤ cut ∧ cut ≤ b.t ∧
      (∀ i, gap (p i) a ≤ 0 ↔ S i) ∧ (∀ i, gap (p i) b ≤ 0 ↔ S i)

theorem dependence (p : Fin 4 → Event) :
    ∃ w : Fin 4 → ℝ, ∑ i, w i = 0 ∧ (∑ i, w i * (p i).x) = 0 ∧
    (∑ i, w i * (p i).y) = 0 ∧ ∃ i, w i ≠ 0 := by
  let q : Fin 4 → Fin 3 → ℝ := fun i j =>
    if j = 0 then 1 else if j = 1 then (p i).x else (p i).y
  have h : ¬LinearIndependent ℝ q := by
    intro hi
    have bad := hi.fintype_card_le_finrank
    simp at bad
  obtain ⟨w, zero, nz⟩ := Fintype.not_linearIndependent_iff.mp h
  refine ⟨w, ?_, ?_, ?_, nz⟩
  · simpa [q, Finset.sum_apply] using congrFun zero 0
  · simpa [q, Finset.sum_apply] using congrFun zero 1
  · simpa [q, Finset.sum_apply] using congrFun zero 2

theorem signs {w : Fin 4 → ℝ} (zero : ∑ i, w i = 0) (nz : ∃ i, w i ≠ 0) :
    (∃ i, 0 < w i) ∧ ∃ j, w j < 0 := by
  obtain ⟨i,hi⟩ := nz
  constructor
  · by_contra! h
    have hh := sum_neg' (s := univ) (fun j _ => h j)
      ⟨i, mem_univ i, lt_of_le_of_ne (h i) hi⟩
    linarith
  · by_contra! h
    have hh := sum_pos' (s := univ) (fun j _ => h j)
      ⟨i, mem_univ i, lt_of_le_of_ne (h i) (Ne.symm hi)⟩
    linarith

theorem cut_negative {p : Fin 4 → Event} {w : Fin 4 → ℝ} {t : ℝ}
    (hp : panel p t) (zero : ∑ i, w i = 0) (hx : ∑ i, w i * (p i).x = 0)
    (hy : ∑ i, w i * (p i).y = 0) (nz : ∃ i, w i ≠ 0) :
    (∑ i, w i * norm (p i)) + 2*t*(∑ i, w i * (p i).t) < 0 := by
  obtain ⟨pos,j,hj⟩ := signs zero nz
  obtain ⟨a,b,ha,hb,one,two⟩ := hp (fun i => 0 < w i) pos ⟨j, not_lt.mpr hj.le⟩
  have neg (z : Event) (h : ∀ i, gap (p i) z ≤ 0 ↔ 0 < w i) :
      (∑ i, w i * norm (p i)) + 2*z.t*(∑ i, w i * (p i).t) < 0 := by
    have he : (∑ i, w i * gap (p i) z) =
        (∑ i, w i * norm (p i)) + 2*z.t*(∑ i, w i * (p i).t) +
        norm z*(∑ i, w i) - 2*z.x*(∑ i, w i*(p i).x) - 2*z.y*(∑ i, w i*(p i).y) := by
      simp only [Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
      apply sum_congr rfl
      intro i _
      unfold gap norm
      ring
    rw [zero,hx,hy] at he
    have strict (i : Fin 4) (hw : w i < 0) : 0 < gap (p i) z :=
      lt_of_not_ge (fun le => (not_lt.mpr hw.le) ((h i).mp le))
    have result : (∑ i, w i * gap (p i) z) < 0 := by
      apply sum_neg'
      · intro i _
        rcases lt_trichotomy (w i) 0 with u | u | u
        · exact (mul_neg_of_neg_of_pos u (strict i u)).le
        · simp [u]
        · exact mul_nonpos_of_nonneg_of_nonpos u.le ((h i).mpr u)
      · exact ⟨j, mem_univ j, mul_neg_of_neg_of_pos hj (strict j hj)⟩
    linarith
  rcases le_total 0 (∑ i, w i * (p i).t) with h | h
  · nlinarith only [neg b two, mul_le_mul_of_nonneg_right hb h]
  · nlinarith only [neg a one, mul_le_mul_of_nonpos_right ha h]

theorem no_plane (p : Fin 4 → Event) (t : ℝ) : ¬ panel p t := by
  intro hp
  obtain ⟨w,h,x,y,nz⟩ := dependence p
  have hn := cut_negative hp h x y nz
  have hn' := cut_negative (w := fun i => -w i) hp (by simp [h]) (by simp [x])
    (by simp [y]) (by simpa using nz)
  simp only [neg_mul, Finset.sum_neg_distrib] at hn'
  linarith

-- A common error allowance in the ordering fraction bounds proper time
-- without requiring the observer to follow a geodesic between the tips.
theorem clock {p e q z l a t d : ℝ} (positive : 0 < 1-p-e)
    (fit : q ≤ p+e) (vol : 0 ≤ z) (count : t-l ≤ z)
    (pairs : (1-q)*z ≤ 2*a) (path : d ≤ t) :
    d ≤ l + 2*a/(1-p-e) := by
  rw [← sub_le_iff_le_add', le_div_iff₀ positive]
  nlinarith only [mul_le_mul_of_nonneg_right fit vol,
    mul_le_mul_of_nonneg_right count positive.le,
    mul_le_mul_of_nonneg_right path positive.le, pairs]

-- a and b are the earlier remaining conformal times, u and v the
-- corresponding middle ones. A common future report requires d ≤ u+v.
theorem both_clocks {a b u v d : ℝ} (first : a-v < d) (second : b-u < d)
    (future : d ≤ u+v) : a < 3*u ∨ b < 3*v := by
  by_contra! h
  linarith

-- In the fully layered reading of consent, incomparability is transitive.
theorem layered {i j k : ℕ} (a : ¬(i < k ∨ k < i)) (b : ¬(j < k ∨ k < j)) :
    ¬ (i < j ∨ j < i) := by
  omega

-- Two launches at each home, one shared comoving separation d.
-- x0 and xs are remaining conformal times at the first and
-- second launches. xp and xq denote the last early absence and
-- first late presence at that station, and likewise for y.
theorem repeated {x0 xs xp xq y0 ys yp yq d gx gy c : ℝ}
    (ax : x0 - yp < d) (ay : y0 - xp < d)
    (bx : d ≤ xs - yq) (by' : d ≤ ys - xq)
    (hx : 0 < x0 - xs) (hy : 0 < y0 - ys)
    (ux : 0 < gx) (uy : 0 < gy)
    (rx : gx * (xp - xq) ≤ c * (x0 - xs))
    (ry : gy * (yp - yq) ≤ c * (y0 - ys)) :
    gx * gy < c * c := by
  have sx : y0 - ys < xp - xq := by linarith
  have sy : x0 - xs < yp - yq := by linarith
  have fx := lt_of_lt_of_le (mul_lt_mul_of_pos_left sx ux) rx
  have fy := lt_of_lt_of_le (mul_lt_mul_of_pos_left sy uy) ry
  have h := mul_lt_mul_of_pos_right fx (mul_pos uy hx)
  have j := mul_lt_mul_of_pos_left fy (lt_trans (mul_pos ux hy) fx)
  apply lt_of_mul_lt_mul_right _ (mul_pos hx hy).le
  nlinarith only [h,j]

assert_no_sorry repeated
assert_no_sorry layered
assert_no_sorry both_clocks
assert_no_sorry no_plane
assert_no_sorry clock
end Loom.Diamond
