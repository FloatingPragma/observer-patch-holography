import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Finite past-cone comparison. A ray index includes its cut and direction.
A mode index includes its cut. Separate the measured contrast from the
calibration to signed integrated signals and the focusing hypothesis.
No physical distance, angular measure or light propagation is inferred
from the indexing of records.
-/

namespace Thread.Cone

open Finset

variable {I A J : Type*} {modes : Finset I} {rays : Finset A} {depth : Finset J}
  {b μ : I → ℝ} {Ω x d : A → ℝ} {κ e B L : ℝ}

/-- A nuisance term cancelled by the contrast can be removed before using
the error budget. The error bound must hold for the same weighted reading. -/
theorem contrast {y u : I → ℝ} {δ : ℝ}
    (report : L + δ ≤ |∑ m ∈ modes, b m * y m|)
    (offset : ∑ m ∈ modes, b m * u m = 0)
    (error : |∑ m ∈ modes, b m * (y m - μ m - u m)| ≤ δ) :
    L ≤ |∑ m ∈ modes, b m * μ m| := by
  simp_rw [mul_sub, sum_sub_distrib, offset, sub_zero] at error
  have h := abs_add_le (∑ m ∈ modes, b m * μ m)
    ((∑ m ∈ modes, b m * y m) - ∑ m ∈ modes, b m * μ m)
  rw [add_sub_cancel] at h
  exact le_of_add_le_add_right (report.trans (h.trans (add_le_add le_rfl error)))

/-- A signed directional measurement can be smaller than the integral of
the magnitude. The inequality covers zero depth weight without division. -/
theorem ray {w f : J → ℝ} {signal loss : ℝ}
    (coupling : 0 < κ) (hw : ∀ j ∈ depth, 0 ≤ w j)
    (integral : |signal| ≤ ∑ j ∈ depth, w j * |f j|)
    (optical : κ / 2 * (∑ j ∈ depth, w j * (f j) ^ 2) ≤ loss) :
    κ / 2 * signal ^ 2 ≤ (∑ j ∈ depth, w j) * loss := by
  have cs := sum_sq_le_sum_mul_sum_of_sq_eq_mul
    (r := fun j => w j * |f j|) depth hw
    (fun j hj => mul_nonneg (hw j hj) (sq_nonneg (f j)))
    (fun j _ => by rw [mul_pow, sq_abs]; ring)
  have h := (pow_le_pow_left₀ (abs_nonneg _) integral 2).trans cs
  rw [sq_abs] at h
  refine (mul_le_mul_of_nonneg_left h (by positivity : 0 ≤ κ / 2)).trans ?_
  rw [mul_left_comm]
  exact mul_le_mul_of_nonneg_left optical (sum_nonneg hw)

/-- One sufficient calibration for angular Bessel. Use columns that are
orthonormal in the solid-angle weights and zero outside their own cuts.
The measured modes need not span every angular signal. -/
theorem angular [DecidableEq I] {φ : I → A → ℝ}
    (solid : ∀ a ∈ rays, 0 ≤ Ω a)
    (ortho : ∀ m ∈ modes, ∀ n ∈ modes,
      (∑ a ∈ rays, Ω a * φ m a * φ n a) = if m = n then 1 else 0)
    (projection : ∀ m ∈ modes, ∑ a ∈ rays, Ω a * φ m a * x a = e * μ m) :
    e ^ 2 * (∑ m ∈ modes, μ m ^ 2) ≤ ∑ a ∈ rays, Ω a * x a ^ 2 := by
  let z (a : A) := ∑ n ∈ modes, φ n a * (e * μ n)
  have hz (m : I) (hm : m ∈ modes) :
      ∑ a ∈ rays, Ω a * φ m a * z a = e * μ m := by
    unfold z
    simp_rw [mul_sum]
    rw [sum_comm]
    calc
      _ = ∑ n ∈ modes, (if m = n then 1 else 0) * (e * μ n) := by
        refine sum_congr rfl fun n hn => ?_
        rw [← ortho m hm n hn, sum_mul]
        exact sum_congr rfl fun a _ => by ring
      _ = _ := by simp [hm]
  have inner (y : A → ℝ) (hy : ∀ m ∈ modes, ∑ a ∈ rays, Ω a * φ m a * y a = e * μ m) :
      ∑ a ∈ rays, Ω a * z a * y a = e ^ 2 * ∑ m ∈ modes, μ m ^ 2 := by
    unfold z
    simp_rw [mul_sum, sum_mul]
    rw [sum_comm]
    refine sum_congr rfl fun m hm => ?_
    calc
      _ = (∑ a ∈ rays, Ω a * φ m a * y a) * (e * μ m) := by
        rw [sum_mul]
        exact sum_congr rfl fun a _ => by ring
      _ = _ := by rw [hy m hm]; ring
  have point (a : A) (ha : a ∈ rays) :
      2 * (Ω a * z a * x a) ≤ Ω a * z a * z a + Ω a * x a ^ 2 := by
    linarith only [mul_nonneg (solid a ha) (sq_nonneg (x a - z a))]
  have h := sum_le_sum point
  rw [← mul_sum, sum_add_distrib, inner x projection, inner z hz] at h
  linarith only [h]

/-- For a vector signal apply angular to the product of rays and tangent
components. Regroup the squares before applying the optical inequality,
so each physical loss is counted once. -/
theorem components {P : Type*} {axes : Finset P} {v : A × P → ℝ}
    (magnitude : ∀ a ∈ rays, ∑ p ∈ axes, v (a,p) ^ 2 = x a ^ 2)
    (projected : e ^ 2 * (∑ m ∈ modes, μ m ^ 2) ≤
      ∑ u ∈ rays ×ˢ axes, Ω u.1 * v u ^ 2) :
    e ^ 2 * (∑ m ∈ modes, μ m ^ 2) ≤ ∑ a ∈ rays, Ω a * x a ^ 2 := by
  refine projected.trans_eq ?_
  rw [sum_product]
  refine sum_congr rfl fun a ha => ?_
  rw [← magnitude a ha, mul_sum]

/-- The depth sums W can differ across both directions and cuts.
The angular inequality must use the same calibrated modes as the report. -/
theorem focusing {w f : A → J → ℝ} {W : A → ℝ}
    (coupling : 0 < κ) (size : 0 < B) (lower : 0 ≤ L)
    (measured : L ≤ |∑ m ∈ modes, b m * μ m|)
    (norm : ∑ m ∈ modes, b m ^ 2 = B)
    (solid : ∀ a ∈ rays, 0 ≤ Ω a)
    (weight : ∀ a ∈ rays, ∀ j ∈ depth, 0 ≤ w a j)
    (mass : ∀ a ∈ rays, ∑ j ∈ depth, w a j = W a)
    (integral : ∀ a ∈ rays, |x a| ≤ ∑ j ∈ depth, w a j * |f a j|)
    (optical : ∀ a ∈ rays, κ / 2 * (∑ j ∈ depth, w a j * (f a j) ^ 2) ≤ d a)
    (bessel : e ^ 2 * (∑ m ∈ modes, μ m ^ 2) ≤ ∑ a ∈ rays, Ω a * x a ^ 2) :
    κ * e ^ 2 * L ^ 2 ≤ 2 * B * ∑ a ∈ rays, Ω a * W a * d a := by
  have reading := pow_le_pow_left₀ lower measured 2
  rw [sq_abs] at reading
  have cs := reading.trans (sum_mul_sq_le_sq_mul_sq modes b μ)
  rw [norm] at cs
  have point (a : A) (ha : a ∈ rays) :
      κ / 2 * (Ω a * x a ^ 2) ≤ Ω a * W a * d a := by
    rw [mul_left_comm, mul_assoc (Ω a), ← mass a ha]
    exact mul_le_mul_of_nonneg_left
      (ray coupling (weight a ha) (integral a ha) (optical a ha)) (solid a ha)
  have total := sum_le_sum point
  rw [← mul_sum] at total
  calc
    _ ≤ κ * e ^ 2 * (B * ∑ m ∈ modes, μ m ^ 2) :=
      mul_le_mul_of_nonneg_left cs (by positivity)
    _ = 2 * B * (κ / 2 * (e ^ 2 * ∑ m ∈ modes, μ m ^ 2)) := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left
      ((mul_le_mul_of_nonneg_left bessel (by positivity : 0 ≤ κ / 2)).trans total)
      (by positivity)

/-- Apply to q = Ω W. At least one direction carrying positive weight
incurs the stated loss. A positive total weight is needed for division. -/
theorem largest {q : A → ℝ}
    (size : 0 < B) (weight : ∀ a ∈ rays, 0 ≤ q a)
    (mass : 0 < ∑ a ∈ rays, q a)
    (budget : κ * e ^ 2 * L ^ 2 ≤ 2 * B * ∑ a ∈ rays, q a * d a) :
    ∃ a ∈ rays, 0 < q a ∧ κ * e ^ 2 * L ^ 2 / (2 * B * ∑ i ∈ rays, q i) ≤ d a := by
  let c := κ * e ^ 2 * L ^ 2 / (2 * B * ∑ i ∈ rays, q i)
  have mean : (∑ a ∈ rays, q a) * c ≤ ∑ a ∈ rays, q a * d a := by
    rw [mul_comm, ← le_div_iff₀ mass]
    unfold c
    rw [← div_div]
    exact div_le_div_of_nonneg_right
      ((div_le_iff₀' (by positivity : 0 < 2 * B)).mpr budget) mass.le
  rw [sum_mul] at mean
  by_contra absent
  have strict (a : A) (ha : a ∈ rays) (hp : 0 < q a) : q a * d a < q a * c :=
    mul_lt_mul_of_pos_left (lt_of_not_ge fun h => absent ⟨a, ha, hp, h⟩) hp
  obtain ⟨a, ha, hn⟩ := exists_ne_zero_of_sum_ne_zero mass.ne'
  apply (not_lt_of_ge mean) (sum_lt_sum _ ⟨a, ha, strict a ha ((weight a ha).lt_of_ne hn.symm)⟩)
  intro i hi
  rcases (weight i hi).eq_or_lt with hz | hp
  · simp [← hz]
  · exact (strict i hi hp).le

assert_no_sorry contrast
assert_no_sorry ray
assert_no_sorry angular
assert_no_sorry components
assert_no_sorry focusing
assert_no_sorry largest
#print axioms contrast
#print axioms ray
#print axioms angular
#print axioms components
#print axioms focusing
#print axioms largest

end Thread.Cone
