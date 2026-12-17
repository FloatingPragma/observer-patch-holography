import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Flux of a conditioned lazy walk through an interior edge.
The current is an observable hypothesis. The spatial conclusion uses
the separate first variation of a spherical radial ruler. -/

namespace V5Common.Flux
open Real
noncomputable section

def potential (x : ℝ) : ℝ := -2 * cos x / sin x

def conductance (n l x y : ℝ) : ℝ :=
  (2 * sin x ^ 2 / n) * (sin y / (4 * l * sin x))

theorem edge {n l x θ : ℝ} (hn : n ≠ 0) (hl : l ≠ 0)
    (hu : sin x ≠ 0) (hv : sin (x + θ) ≠ 0) :
    conductance n l x (x + θ) * (potential (x + θ) - potential x) =
      sin θ / (n * l) := by
  calc
    _ = (sin (x + θ) * cos x - cos (x + θ) * sin x) / (n * l) := by
      unfold conductance potential
      field_simp
      ring
    _ = _ := by rw [← sin_sub, add_sub_cancel_left]

theorem spectral {l θ : ℝ} (eigen : l = (1 + cos θ) / 2) :
    4 * l * (1 - l) = sin θ ^ 2 := by
  rw [eigen]
  nlinarith [sin_sq_add_cos_sq θ]

/-- The killing lifetime and the single-contact action cancel all
    normalization constants except the finite angular spacing factor. -/
theorem scale {n l θ k T J : ℝ} (hn : n * θ = π)
    (eigen : l = (1 + cos θ) / 2) (hl : l ≠ 0) (hm : 1 - l ≠ 0)
    (life : T = 1 / (1 - l)) (action : k = π / 4) :
    J / (k * T) = J * (sin θ / θ) * (sin θ / (n * l)) := by
  calc
    _ = J * (4 * l * (1 - l)) / (n * θ * l) := by
      rw [hn, action, life]
      have hp := Real.pi_ne_zero
      field_simp
    _ = _ := by rw [spectral eigen]; ring

theorem drop {n x θ l k T J H₀ H₁ : ℝ}
    (grid : n * θ = π) (step : 0 < θ) (lo : 0 < x) (hi : x + θ < π)
    (eigen : l = (1 + cos θ) / 2) (life : T = 1 / (1 - l)) (action : k = π / 4)
    (current : conductance n l x (x + θ) * (H₀ - H₁) = J / (k * T)) :
    H₀ - H₁ = J * (sin θ / θ) * (potential (x + θ) - potential x) ∧
    (H₀ - H₁) / (potential (x + θ) - potential x) = J * (sin θ / θ) := by
  have hn : n ≠ 0 := by
    intro h
    rw [h, zero_mul] at grid
    exact pi_ne_zero grid.symm
  have hu := (sin_pos_of_pos_of_lt_pi lo (by linarith)).ne'
  have hv := (sin_pos_of_pos_of_lt_pi (add_pos lo step) hi).ne'
  have hs := (sin_pos_of_pos_of_lt_pi step (by linarith)).ne'
  have hz : 4 * l * (1 - l) ≠ 0 := by
    rw [spectral eigen]
    exact pow_ne_zero 2 hs
  have hl : l ≠ 0 := by
    intro h
    simp [h] at hz
  have hm : 1 - l ≠ 0 := right_ne_zero_of_mul hz
  have eq := edge hn hl hu hv
  have nz : conductance n l x (x + θ) * (potential (x + θ) - potential x) ≠ 0 := by
    rw [eq]
    exact div_ne_zero hs (mul_ne_zero hn hl)
  have h : H₀ - H₁ = J * (sin θ / θ) * (potential (x + θ) - potential x) := by
    apply mul_left_cancel₀ (left_ne_zero_of_mul nz)
    rw [current, scale grid eigen hl hm life action, ← eq]
    ring
  exact ⟨h, (div_eq_iff (right_ne_zero_of_mul nz)).mpr h⟩

/-- At finite depth h counts continuations, g counts continuations one
    step longer and Z normalizes station weights. -/
theorem finite_edge {h g nextH Z : ℝ} (hg : g ≠ 0) :
    (h*g/Z) * (nextH/g) = h*nextH/Z := by
  rw [div_mul_div_comm, mul_right_comm h g nextH, mul_div_mul_right _ _ hg]

/-- A product-ratio correction transfers the ideal slope to any
    separately calibrated conductance and normalization count. -/
theorem finite_drop {dF dH c T b U k J M : ℝ}
    (hd : dF ≠ 0) (hb : b ≠ 0) (hu : U ≠ 0) (hk : k ≠ 0)
    (ideal : k*T*c*(M*dF) = J) (measured : b*dH = J/(k*U)) :
    dH/dF = M*(T*c)/(U*b) := by
  rw [← ideal] at measured
  have s := (eq_div_iff (mul_ne_zero hk hu)).mp measured
  apply (div_eq_div_iff hd (mul_ne_zero hu hb)).mpr
  apply mul_left_cancel₀ hk
  convert s using 1 <;> ring

/-- Quotient rule for F = -2 v/u where dx/dr = 2/N, u = sin x, v = cos x. -/
theorem slope {r N u v : ℝ} (hu : u = 2*r*N) (unit : u^2 + v^2 = 1) :
    -2 * ((-u * (2/N)) * u - v * (v * (2/N))) / u^2 = 1 / (r^2 * N^3) := by
  calc
    _ = 4 * (u^2 + v^2) / (N*u^2) := by ring
    _ = _ := by rw [unit, hu]; ring

/-- Stationarity of the areal coordinate fixes the change of the old
    coordinate. The radial Jacobian and scale have different variations. -/
theorem fixed_radius {r N h hr dx dj df : ℝ}
    (hold : dx + r*h = 0) (jac : dj = h + r*hr)
    (inverse : df = -2*r*dx + 2*N^2*(dj-h)) :
    df = 2*r^2*h + 2*r*N^2*hr := by
  rw [inverse, jac, eq_neg_of_add_eq_zero_left hold]
  ring

/-- Linear radial metric response at fixed areal coordinate.
    fh is the first variation of the inverse radial metric, after
    subtracting the moving-coordinate contribution. -/
theorem metric {r N H Hr h hr fh : ℝ} (hr0 : r ≠ 0) (hN : N ≠ 0)
    (lapse : h = N*H) (prod : hr = -(r/N)*H + N*Hr)
    (radial : fh = 2*r^2*h + 2*r*N^2*hr) :
    -(r/2)*fh = -r^2*(r*h + N^2*hr) ∧
    -r^2*(r*h + N^2*hr) = -r^2*N^3*Hr ∧
    -r^2*N^3*Hr = -Hr / (1 / (r^2*N^3)) := by
  refine ⟨by rw [radial]; ring, ?_, ?_⟩
  · rw [prod, lapse]
    field_simp
    ring
  · field_simp

assert_no_sorry edge
assert_no_sorry drop
assert_no_sorry finite_edge
assert_no_sorry finite_drop
assert_no_sorry slope
assert_no_sorry fixed_radius
assert_no_sorry metric
#print axioms drop
#print axioms metric
end
end V5Common.Flux
