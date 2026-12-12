import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Two charged readings around a neutral passage.

The hypotheses concern three resolved records with matched input and output
calibrations. A clock reads the real part x of a unit phase z. The three
relative phases in this test are 1, z, z³. No physical lepton, source,
dispersion relation, polarity, mixing matrix or range is postulated here.
-/

namespace OPH.NeutralFlavourReadout

/-- The all-start partition at two equal-arm probes. a denotes arrival
conditional on sending, p the particular source frequency. -/
theorem all_starts (p a : ℝ) :
    p * (2 / 3) + p * (2 / 9) + p * (1 - a) / 9 + p * a * (2 / 27) +
      p * a * (2 / 81) + p * a / 81 = p := by ring

theorem accepted (p a q joint : ℝ) (hp : p ≠ 0) (ha : a ≠ 0)
    (h : joint = p * a * q / 81) : 81 * joint / (p * a) = q := by
  rw [h]
  field_simp

/-- The three coefficients are products of pairs of mode weights. -/
def survival (x ab bc ac : ℝ) : ℝ :=
  1 - 2 * ((1 - x) * ab + 2 * (1 - x^2) * bc + (1 + 3*x - 4*x^3) * ac)

/-- The squared norm of a + b z + c z³, with z = x + i y. -/
theorem survival_identity (x y a b c : ℝ) (clock : x^2 + y^2 = 1)
    (total : a + b + c = 1) :
    (a + b*x + c*(x^3 - 3*x*y^2))^2 +
    (b*y + c*(3*x^2*y - y^3))^2 = survival x (a*b) (b*c) (a*c) := by
  have hy : y^2 = 1 - x^2 := by linarith
  have hi : b*y + c*(3*x^2*y - y^3) = (b+c*(3*x^2-y^2))*y := by ring
  rw [hi, mul_pow, hy]
  unfold survival
  linear_combination (a+b+c+1) * total

/-- Three charged survival frequencies at the specified clock values recover
all three products. The other six transition frequencies are unused. -/
theorem recover (ab bc ac u v w : ℝ)
    (hu : u = 1 - survival (3/4) ab bc ac)
    (hv : v = 1 - survival (1/2) ab bc ac)
    (hw : w = 1 - survival (1/4) ab bc ac) :
    26*u - 31*v + 38*w/3 = ab ∧ -14*u + 16*v - 6*w = bc ∧
    4*u - 4*v + 4*w/3 = ac := by
  rw [hu, hv, hw]
  unfold survival
  exact ⟨by ring, by ring, by ring⟩

private theorem drop_eq (x r s t : ℝ) (hx : x ≠ 1)
    (h : (1-x)*r + 2*(1-x^2)*s + (1+3*x-4*x^3)*t = 0) :
    r + 2*(1+x)*s + (1+2*x)^2*t = 0 := by
  apply (mul_eq_zero.mp (show (1-x)*(r + 2*(1+x)*s + (1+2*x)^2*t) = 0 by
    linear_combination h)).resolve_left (sub_ne_zero.mpr hx.symm)

private theorem slope (x y r s t : ℝ) (hxy : x ≠ y)
    (hx : r + 2*(1+x)*s + (1+2*x)^2*t = 0)
    (hy : r + 2*(1+y)*s + (1+2*y)^2*t = 0) :
    s + 2*(1+x+y)*t = 0 := by
  have h : (x-y)*(s + 2*(1+x+y)*t) = 0 := by
    linear_combination hx / 2 - hy / 2
  exact (mul_eq_zero.mp h).resolve_left (sub_ne_zero.mpr hxy)

/-- The kernel of the readout on unconstrained products is trivial at
any three distinct clock readings away from a full return. -/
theorem three_clocks (x y z r s t : ℝ) (hx : x ≠ 1) (hy : y ≠ 1) (hz : z ≠ 1)
    (hxy : x ≠ y) (hxz : x ≠ z) (hyz : y ≠ z)
    (a : survival x r s t = 1) (b : survival y r s t = 1) (c : survival z r s t = 1) :
    r = 0 ∧ s = 0 ∧ t = 0 := by
  unfold survival at a b c
  have u := drop_eq x r s t hx (by linarith)
  have v := drop_eq y r s t hy (by linarith)
  have w := drop_eq z r s t hz (by linarith)
  have p := slope x y r s t hxy u v
  have q := slope x z r s t hxz u w
  have e : (y-z)*t = 0 := by linear_combination p / 2 - q / 2
  have ht := (mul_eq_zero.mp e).resolve_left (sub_ne_zero.mpr hyz)
  rw [ht, mul_zero, add_zero] at p
  rw [ht, p] at u
  simp at u
  exact ⟨u, p, ht⟩

/-- Each weight is nonnegative, so its square identifies it. -/
theorem weight_squares (a b c : ℝ) (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0) :
    (a*b)*(a*c)/(b*c) = a^2 ∧ (a*b)*(b*c)/(a*c) = b^2 ∧
    (b*c)*(a*c)/(a*b) = c^2 := by
  exact ⟨by field_simp, by field_simp, by field_simp⟩

/-- Holds for a reciprocal three-channel instrument. The three row sums
alone would leave an unmeasured antisymmetric part. -/
theorem appearance (a b c p q r : ℝ) (ha : a+p+q = 1) (hb : p+b+r = 1)
    (hc : q+r+c = 1) : p = (1-a-b+c)/2 ∧ q = (1-a-c+b)/2 ∧
    r = (1-b-c+a)/2 := by
  exact ⟨by linarith, by linarith, by linarith⟩

/-- For the six-cycle transfer an equal arrival effect must have vanishing
outer cross term. Only two clock readings pass this necessary test. -/
theorem rim_uniform (x : ℝ) (lo : -1 ≤ x)
    (cross : -(x-1)^2 * (2*x+1) * (2*x+3) / 9 = 0) :
    x = 1 ∨ x = -(1/2) := by
  have h : -(x-1)^2 * (2*x+1) * (2*x+3) = 0 := by linarith
  have h' := (mul_eq_zero.mp h).resolve_right (by linarith)
  rcases mul_eq_zero.mp h' with a | b
  · left
    nlinarith [sq_nonneg (x-1)]
  · exact Or.inr (by linarith)

/-- Electron-row weights in any order have this symmetric product sum,
with s and r the squared sines of the 12 and 13 angles. The bounds are
deliberately looser than the ranges needed by the instrument test. -/
theorem electron_products (s r : ℝ) (h₀ : 1/4 ≤ s) (h₁ : s ≤ 3/4)
    (h₂ : 0 ≤ r) (h₃ : r ≤ 1/2) :
    3/16 ≤ (1-r)^2*s*(1-s) + r*(1-r) := by
  have a : 0 ≤ (1-r)^2 * ((s-1/4)*(3/4-s)) :=
    mul_nonneg (sq_nonneg _) (mul_nonneg (by linarith) (by linarith))
  have b : 0 ≤ r*(10-13*r) := mul_nonneg h₂ (by linarith)
  linarith only [a, b]

/-- A single receiver comparison suffices for exclusion. The clock may
miss its nominal zero by 1/32. The pair products can have any ordering. -/
theorem clock_bound (x ab bc ac : ℝ) (xl : -(1/32) ≤ x) (xh : x ≤ 1/32)
    (h₀ : 0 ≤ ab) (h₁ : 0 ≤ bc) (h₂ : 0 ≤ ac) (hp : 3/16 ≤ ab+bc+ac) :
    survival x ab bc ac ≤ 53/80 := by
  have hsq : x^2 ≤ 1/1024 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr xh) (sub_nonneg.mpr xl)]
  have cube : x^3 ≤ 1/32768 := by
    nlinarith [mul_le_mul_of_nonneg_right xh (sq_nonneg x)]
  have a : 0 ≤ (1-x-9/10)*ab := mul_nonneg (by linarith) h₀
  have b : 0 ≤ (2*(1-x^2)-9/10)*bc := mul_nonneg (by linarith) h₁
  have c : 0 ≤ (1+3*x-4*x^3-9/10)*ac := mul_nonneg (by linarith) h₂
  unfold survival
  linarith only [a, b, c, hp]

/-- Even 1/20 absolute downward error on a return of at least 18/25
leaves it above the threshold of the three calibrated phases. -/
theorem distinguish (p q : ℝ) (hp : 18/25 ≤ p) (hq : q ≤ 53/80) :
    q < p - 1/20 := by linarith

end OPH.NeutralFlavourReadout
