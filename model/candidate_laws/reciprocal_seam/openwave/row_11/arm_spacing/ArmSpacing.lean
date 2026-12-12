import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-!
Two calibrations of the three nine-site electric comparisons. The cut
identities, graph counts and interpretation of the work are given separately
in README.md and checked on the finite inputs in check.py.
-/

namespace ReciprocalSeam.ArmSpacing

/-- A common unit and zero give the same ratio of the two differences. -/
theorem common_calibration (a s b x y z : ℝ) (p q : ℤ)
    (h₀ : x = s * a + b)
    (h₁ : y = s * (a + p / 2) + b)
    (h₂ : z = s * (a + q / 2) + b) :
    (y - x) * q = (z - x) * p := by
  rw [h₀, h₁, h₂]
  ring

/-- Give the benchmark's upper two readings half a unit each way.
The light reading x is the normalizing unit. -/
theorem rounded (y z : ℝ) (p q : ℤ) (hp : 0 < p) (hq : 0 < q)
    (scale : (y - 1) * q = (z - 1) * p)
    (loY : 413 / 2 ≤ y) (hiY : y ≤ 415 / 2)
    (loZ : 6953 / 2 ≤ z) (hiZ : z ≤ 6955 / 2) :
    6 ≤ p ∧ 101 ≤ q ∧ (q = 101 → p = 6) := by
  have pq : (0 : ℝ) < p := by exact_mod_cast hp
  have qq : (0 : ℝ) < q := by exact_mod_cast hq
  have low : (q : ℝ) < 17 * p := by
    linarith only [qq, scale, mul_le_mul_of_nonneg_right loY qq.le,
      mul_le_mul_of_nonneg_right hiZ pq.le]
  have high : 84 * (p : ℝ) < 5 * q := by
    linarith only [qq, scale, mul_le_mul_of_nonneg_right hiY qq.le,
      mul_le_mul_of_nonneg_right loZ pq.le]
  have h₁ : q < 17 * p := by exact_mod_cast low
  have h₂ : 84 * p < 5 * q := by exact_mod_cast high
  omega

theorem rounded_witness :
    (413 : ℝ) / 2 < 1 + 3476 * 6 / 101 ∧
    (1 : ℝ) + 3476 * 6 / 101 < 415 / 2 := by norm_num

/-- Literal central values give the reduced fraction 103/1738. -/
theorem literal (p q : ℤ) (hq : 0 < q)
    (scale : ((207 : ℝ) - 1) * q = (3477 - 1) * p) :
    1738 ∣ q ∧ 1738 ≤ q := by
  have hr : 103 * (q : ℝ) = 1738 * p := by linarith only [scale]
  have h : 103 * q = 1738 * p := by exact_mod_cast hr
  have eq : q = 1738 * (135 * p - 8 * q) := by linarith only [h]
  exact ⟨⟨_, eq⟩, by omega⟩

/-- The polarized overlap counts m edges. The other product forces m even. -/
theorem sharp_gap (A B : ℝ) (m d N : ℤ)
    (h : 36 * (B - A) = 9 * m) (j : 36 * (B - A) = 18 * d)
    (span : m ≤ N) :
    B = A + d / 2 ∧ 2 * d ≤ N := by
  have twice : (m : ℝ) = 2 * d := by linarith only [h,j]
  have he : m = 2 * d := by exact_mod_cast twice
  exact ⟨by linarith only [j], by omega⟩

/-- On one seam, u and v are the mean and variance of the variable flux,
U and V those for another label. The bound is checked on all cuts.
F can be any common real reference. -/
theorem one_seam (F u v U V : ℝ)
    (test : V - 49 * v + 49 / 48 * (U - u)^2 ≤ 73 / 12) :
    (F + U)^2 + V - 49 * ((F + u)^2 + v) ≤ 73 / 12 := by
  linarith only [test, sq_nonneg (48 * F + 49 * u - U)]

/-- Dual bound used on each seam with mean flux m and potential drop w. -/
theorem potential (m w : ℝ) : 2 * m * w - w^2 ≤ m^2 := by
  linarith only [sq_nonneg (m - w)]

/-- The two alternating pairs on each side of T00 contribute variance
9/4 per path link with multiplicity. k pairs occupy adjacent sites. -/
theorem baseline (M V T k : ℝ) (direct : k ≤ 4)
    (lengths : 8 - k ≤ T)
    (mean : 24 - (33 / 2 - 9 * k / 8) ≤ M) (variance : 9 * T / 4 ≤ V) :
    21 ≤ M + V := by linarith

/-- The five-site six-word side and two alternating pairs on the other
side have independent flux, even on links visited by both sides. -/
theorem shifted (M V : ℝ) (mean : 26 / 3 ≤ M)
    (variance : 4 * 2 + 2 * (9 / 4) ≤ V) : 21 ≤ M + V := by linarith

/-- X and Y are the raw sums, 36 times the quoted electric works.
A common positive scale and nonnegative extra work are allowed. -/
theorem absolute (X Y s b : ℝ) (N : ℕ) (pos : 0 < s) (extra : 0 ≤ b)
    (floorX : 21 ≤ X) (seams : Y - 49 * X ≤ 73 / 12 * N)
    (target : 6953 / 2 * (s * X + b) ≤ s * Y + b) :
    11832 ≤ N := by
  have h : 6953 / 2 * X ≤ Y := by
    apply le_of_mul_le_mul_left _ pos
    linarith only [target, extra]
  have edges : (11831 : ℝ) < N := by linarith only [floorX, seams, h]
  have e : 11831 < N := by exact_mod_cast edges
  omega

/-- An exact parity consequence of equal squared sums for one switch.
Here D is the original oriented sum along its path of length L. -/
theorem even_switch (D L : ℤ) (length : 1 ≤ L)
    (equal : 6 * D + 9 * L = 0) : 2 ∣ L ∧ 2 ≤ L := by omega

/-- The quadratic for integral references takes its maximum on either
side of the vertex. The tests at k and k+1 are in check.py. -/
theorem integral_seam (F k : ℤ) (u v U V : ℝ)
    (left : 4 * (k : ℝ) ≤ U - 5 * u) (right : U - 5 * u ≤ 4 * ((k : ℝ) + 1))
    (h : (k + U)^2 + V - 5 * ((k + u)^2 + v) ≤ 6)
    (j : (k + 1 + U)^2 + V - 5 * ((k + 1 + u)^2 + v) ≤ 6) :
    (F + U)^2 + V - 5 * ((F + u)^2 + v) ≤ 6 := by
  rcases (show F ≤ k ∨ k + 1 ≤ F by omega) with a | b
  · have t : (F : ℝ) ≤ k := by exact_mod_cast a
    linarith only [h, sq_nonneg ((k : ℝ) - F),
      mul_nonneg (sub_nonneg.mpr t) (sub_nonneg.mpr left)]
  · have t : (k : ℝ) + 1 ≤ F := by exact_mod_cast b
    linarith only [j, sq_nonneg ((F : ℝ) - (k + 1)),
      mul_nonneg (sub_nonneg.mpr t) (sub_nonneg.mpr right)]

theorem integral_links (X Y : ℝ) (N : ℕ)
    (floorX : 23 ≤ X) (seams : Y - 5 * X ≤ 6 * N)
    (target : 6953 / 2 * X ≤ Y) : 13308 ≤ N ∧ (31 ≤ X → 17937 ≤ N) := by
  have e : (13307 : ℝ) < N := by linarith
  have e' : 13307 < N := by exact_mod_cast e
  refine ⟨by omega, ?_⟩
  intro bound
  have f : (17936 : ℝ) < N := by linarith
  have f' : 17936 < N := by exact_mod_cast f
  omega

end ReciprocalSeam.ArmSpacing
