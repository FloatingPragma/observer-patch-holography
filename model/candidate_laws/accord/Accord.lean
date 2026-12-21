import ObserverPatchHolography.EinsteinBranch.StationarityReadout
import Mathlib.Tactic

/-! Algebra of a weak charge-preserving exchange clock and regional weights.
The operator reduction, geometric reading and instrument calibrations are
separate hypotheses. No assertion that an internal spin is a spatial mode. -/

namespace OPH.Accord

noncomputable def q (n k t : ℝ) : ℝ :=
  ((1-t)/k + t*(1/(n+2*k) - 1/(n-2*k))) / (8*k)

-- Two off-resonant virtual transitions and the within-branch transition.
theorem shift {n k t : ℝ} (hk : 0 < k) (hp : n+2*k ≠ 0) (hm : n-2*k ≠ 0) :
    8*k^2*(n^2-4*k^2)*q n k t = n^2-4*k^2 - t*n^2 := by
  have hp' : (n+2*k)*(1/(n+2*k)) = 1 := by rw [one_div, mul_inv_cancel₀ hp]
  have hm' : (n-2*k)*(1/(n-2*k)) = 1 := by rw [one_div, mul_inv_cancel₀ hm]
  have he : 8*k*q n k t = (1-t)/k + t*(1/(n+2*k) - 1/(n-2*k)) := by
    unfold q
    exact mul_div_cancel₀ _ (by positivity)
  have hd : k * ((1-t)/k) = 1-t := mul_div_cancel₀ _ hk.ne'
  linear_combination k*(n^2-4*k^2)*he + (n^2-4*k^2)*hd +
    k*t*(n-2*k)*hp' - k*t*(n+2*k)*hm'

-- Isotropy or the 12-port average gives the two transition weights.
theorem clock_law {n k th tl : ℝ} (hn : 0 < n) (hk : 0 < k)
    (hp : n+2*k ≠ 0) (hm : n-2*k ≠ 0)
    (hi : 3*n*th = 2*(n+1)) (lo : 3*n*tl = 2*(n-1)) :
    6*k^2*(n^2-4*k^2)*(q n k th - q n k tl)/n = -1 := by
  apply (div_eq_iff hn.ne').mpr
  linear_combination (3/4)*shift (t:=th) hk hp hm - (3/4)*shift (t:=tl) hk hp hm
    - (n/4)*hi + (n/4)*lo

theorem round_factor (j : ℝ) :
    (2*j+1)^2-4 = (2*j)*(2*j+2)-3 := by ring

-- Changing the clock cannot preserve a universal positive calibration at n=3.
theorem change_of_sign {a b : ℝ}
    (one : 6*(3^2-4)*a = -1)
    (two : 6*2^2*(3^2-4*2^2)*b = -1) : a < 0 ∧ 0 < b := by
  constructor <;> linarith

-- Each coefficient is an actual signed source amplitude, weighted by the
-- corresponding ball integral. Calibrate once on the same physical domain.
theorem regional {ι : Type*} (s : Finset ι) (e w f D : ι → ℝ)
    (g G r c : ℝ) (gain : g^2 = 24*Real.pi*G*r^2*c)
    (readout : ∀ i ∈ s, 6*D i*f i = g^2*e i) :
    -2*(∑ i ∈ s, w i*(D i*f i)) =
      -4*G*r^2*(2*Real.pi*c*(∑ i ∈ s, w i*e i)) := by
  rw [← mul_assoc, Finset.mul_sum, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i hi
  linear_combination -(w i/3)*readout i hi - (w i*e i/3)*gain

#print axioms shift
#print axioms clock_law
#print axioms round_factor
#print axioms change_of_sign
#print axioms regional

/- A recorded change in work per reference cell and a change of
proper density differ when that cell changes volume. c stands for 4πG,
h for reference enthalpy density and L for the measured −Δ f. -/
theorem cell_residual {c h K f L p q : ℝ} (cell : p = q - 3*h*f) :
    (L-3*K*f)-c*p = (L-c*q)+3*(c*h-K)*f := by
  rw [cell]
  ring

theorem constant_test {c h K f p : ℝ} (nonzero : f ≠ 0)
    (cell : p = 0 - 3*h*f) (admitted : 0 - 3*K*f = c*p) : c*h = K := by
  have h0 : (c*h-K)*f = 0 := by
    rw [cell] at admitted
    linear_combination admitted / 3
  exact sub_eq_zero.mp ((mul_eq_zero.mp h0).resolve_right nonzero)

theorem work_constraint {c h K f L p q : ℝ} (cell : p = q - 3*h*f)
    (background : c*h = K) :
    (L-3*K*f = c*p) ↔ L = c*q := by
  have residual := cell_residual (c:=c) (K:=K) (L:=L) cell
  rw [background, sub_self] at residual
  constructor <;> intro eq <;> linarith

-- One change of gain cannot turn the two different ratios into one.
theorem two_bands {x y : ℝ} (x0 : x ≠ 0) (density : 5*x = 21*y) :
    8*x ≠ 24*y := by
  intro work
  apply x0
  linarith

#print axioms cell_residual
#print axioms constant_test
#print axioms work_constraint
#print axioms two_bands
end OPH.Accord
