import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp

/-! From first-order regional records to static spherical releases.
The metric, the comparison of supported volumes and the error bounds
are observations or hypotheses. No dynamics is added to the seam law. -/

namespace ObserverMonopole

open scoped BigOperators

/-- A normalized cover recovers the integrated rest curvature even for
signed cells of arbitrary distribution. Use the measured quadrature of
the centres, calibrated without the changes of preparation. -/
theorem cover_integral {C I : Type*} [Fintype C] [Fintype I]
    (weight : C → ℝ) (window : C → I → ℝ) (cell : I → ℝ)
    (s e : C → ℝ) (η : ℝ)
    (cover : ∀ i, ∑ c, weight c * window c i = 1)
    (read : ∀ c, s c - e c = η * ∑ i, window c i * cell i) :
    (∑ c, weight c * (s c - e c)) = η * ∑ i, cell i := by
  simp_rw [read]
  simp only [Finset.mul_sum]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun i _ => ?_
  calc
    _ = η * (∑ c, weight c * window c i) * cell i := by
      simp only [Finset.mul_sum, Finset.sum_mul]
      exact Finset.sum_congr rfl fun c _ => by ring
    _ = _ := by rw [cover, mul_one]

/-- Two proposed surveys of one signed measure cannot give a larger
discrepancy than their combined error. The two meshes may differ. -/
theorem common_mass (a b truth ea eb : ℝ)
    (ha : |a - truth| ≤ ea) (hb : |b - truth| ≤ eb) :
    |a - b| ≤ ea + eb := by
  obtain ⟨h₁,h₂⟩ := abs_le.mp ha
  obtain ⟨h₃,h₄⟩ := abs_le.mp hb
  exact abs_le.mpr ⟨by linarith, by linarith⟩

/-- A distinguishable interior word and an auxiliary conditional
report. The latter can raise the baseline entropy while leaving
its slope zero on every fixed-class variation. -/
theorem conditional_extension {E W : Type*} [Fintype E] [Fintype W]
    (delta : E → W → ℝ) (aux : E → ℝ)
    (fixed : ∀ e, ∑ w, delta e w = 0) :
    (∑ e, ∑ w, delta e w * aux e) = 0 := by
  simp_rw [← Finset.sum_mul, fixed, zero_mul, Finset.sum_const_zero]

/-- The flat radial kernel is (r²-d²)₊ / (2r).  The positive part uses
only atoms inside the ball. No assumption about the density is used. -/
noncomputable def window (r d : ℝ) := max (r^2 - d^2) 0 / (2*r)

/-- At a Euclidean reference ball the same displaced boundary contributes
2/R times as much to area as to volume. The integrated scalar-curvature
identity remains a geometric hypothesis on the measured ball. -/
theorem shape_independence (r area volume shift curvature : ℝ) (hr : 0 < r)
    (ibp : r * curvature = -r * area + 2 * volume) :
    (area + 2 * shift / r) - 2 / r * (volume + shift) = -curvature := by
  field_simp
  linarith

/-- A mass unit in the inner ball contributes in full and one outside
the larger ball contributes nothing to the two-radius estimator. -/
theorem atom_difference (a b d : ℝ) (ha : 0 < a) (hab : a < b)
    (hd : 0 ≤ d) :
    2 * (b * window b d - a * window a d) =
      if d ≤ a then b^2 - a^2 else if d ≤ b then b^2 - d^2 else 0 := by
  have hb : 0 < b := ha.trans hab
  unfold window
  split_ifs with h h'
  · rw [max_eq_left (by nlinarith : 0 ≤ b^2 - d^2),
        max_eq_left (by nlinarith : 0 ≤ a^2 - d^2)]
    field_simp
    ring
  · rw [max_eq_left (by nlinarith : 0 ≤ b^2 - d^2),
        max_eq_right (by nlinarith : a^2 - d^2 ≤ 0)]
    field_simp
    ring
  · rw [max_eq_right (by nlinarith : b^2 - d^2 ≤ 0),
        max_eq_right (by nlinarith : a^2 - d^2 ≤ 0)]
    simp

/-- All the cells are in the inner sphere. Sum before eliminating
the unknown internal second moment. The cell is integrated G₀₀. -/
theorem aggregate_difference {I : Type*} [Fintype I]
    (a b : ℝ) (d cell : I → ℝ) (ha : 0 < a) (hab : a < b)
    (hd : ∀ i, 0 ≤ d i ∧ d i ≤ a) :
    2 * (b * (∑ i, window b (d i) * cell i) -
         a * (∑ i, window a (d i) * cell i)) =
      (b^2 - a^2) * ∑ i, cell i := by
  simp only [Finset.mul_sum, ← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  have h := atom_difference a b (d i) ha hab (hd i).1
  rw [if_pos (hd i).2] at h
  linear_combination cell i * h

/-- Falling to zero at the next aperture is incompatible with
nonnegative rest curvature increments at both radii, even when
the inner ball excludes some of the changed material. -/
theorem increasing_signal {I : Type*} [Fintype I]
    (a b : ℝ) (d cell : I → ℝ) (ha : 0 < a) (hab : a < b)
    (hd : ∀ i, 0 ≤ d i) (pos : ∀ i, 0 ≤ cell i) :
    a * (∑ i, window a (d i) * cell i) ≤
    b * (∑ i, window b (d i) * cell i) := by
  simp only [Finset.mul_sum]
  refine Finset.sum_le_sum fun i _ => ?_
  rw [← mul_assoc, ← mul_assoc]
  apply mul_le_mul_of_nonneg_right _ (pos i)
  have h := atom_difference a b (d i) ha hab (hd i)
  have hs := hd i
  split_ifs at h <;> nlinarith

/-- Static trace reversal integrated over the ball. The spatial trace is
the boundary moment minus the measured divergence moment. The proper
release follows by a Gauss sum of the lapse gradient. -/
theorem release_from_cover (q η err rest tr rim ward lapse r a π : ℝ)
    (survey : q = η * rest + err)
    (balance : tr = rim - ward)
    (trace : 2 * lapse = rest + tr)
    (release : 4 * π * r^2 * a = -lapse) :
    -8 * π * η * r^2 * a = q - err + η * (rim - ward) := by
  linear_combination -survey + η * balance + η * trace - 2 * η * release

/-- A finite-volume shortcut to the exterior force. The pressures may
be nonzero inside. Input the outer spatial moment and the finite residual.
This form does not divide by a measured radius difference. -/
theorem release_from_pair (a b r η π sa sb ea eb wa wb rest tr rim ward lapse accel : ℝ)
    (first : sa - ea = η * wa) (second : sb - eb = η * wb)
    (support : 2 * (b * wb - a * wa) = (b^2 - a^2) * rest)
    (balance : tr = rim - ward) (trace : 2 * lapse = rest + tr)
    (release : 4 * π * r^2 * accel = -lapse) :
    -8 * π * η * (b^2 - a^2) * r^2 * accel =
      2 * (b * (sb - eb) - a * (sa - ea)) + η * (b^2 - a^2) * (rim - ward) := by
  linear_combination 2 * a * first - 2 * b * second - η * support +
    η * (b^2 - a^2) * balance + η * (b^2 - a^2) * trace -
    2 * η * (b^2 - a^2) * release

theorem pair_error (a b sa sb ea eb da db truth : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b)
    (h₁ : |da| ≤ ea) (h₂ : |db| ≤ eb)
    (read : truth = b * (sb - db) - a * (sa - da)) :
    |b * sb - a * sa - truth| ≤ b * eb + a * ea := by
  obtain ⟨p,q⟩ := abs_le.mp h₁
  obtain ⟨s,t⟩ := abs_le.mp h₂
  rw [read]
  apply abs_le.mpr
  constructor <;> nlinarith [mul_le_mul_of_nonneg_left p ha,
    mul_le_mul_of_nonneg_left q ha, mul_le_mul_of_nonneg_left s hb,
    mul_le_mul_of_nonneg_left t hb]

/-- Positive measured signal with a total allowance implies attraction. -/
theorem strictly_inward (signal cost gain r accel : ℝ)
    (g : 0 < gain) (h : cost < signal)
    (comparison : |signal + gain * r^2 * accel| ≤ cost) : accel < 0 := by
  by_contra! bad
  have e := (abs_le.mp comparison).2
  linarith [mul_nonneg (mul_nonneg g.le (sq_nonneg r)) bad]

/-- Interior stresses and density may vary with radius. At the tested
sphere a rest reading and a radial boost with γ=2 suffice to recover
its radial stress, with no four-angle survey of the interior. -/
theorem release_and_orbit (r m f rest boosted radial dlogN accel v2 : ℝ)
    (area : r * f = r - 2 * m)
    (boost : boosted = 4 * rest + 3 * radial)
    (curvature : r^3 * radial = 2 * r^2 * f * dlogN - 2 * m)
    (release : accel = -f * dlogN) (orbit : v2 = r * dlogN) :
    -6 * r^2 * accel = 6 * m + r^3 * (boosted - 4 * rest) ∧
    6 * (r - 2 * m) * v2 = 6 * m + r^3 * (boosted - 4 * rest) := by
  constructor
  · linear_combination -6 * r^2 * release - r^3 * boost - 3 * curvature
  · linear_combination 6 * (r - 2 * m) * orbit - 6 * r * dlogN * area -
      r^3 * boost - 3 * curvature

/-- A change in rest curvature can leave every release unchanged when
the boundary spatial moment cancels it. -/
theorem no_release (rest tr lapse r accel π : ℝ) (hp : 0 < π) (hr : 0 < r)
    (cancellation : tr = -rest) (trace : 2 * lapse = rest + tr)
    (release : 4 * π * r^2 * accel = -lapse) : accel = 0 := by
  have h : 4 * π * r^2 * accel = 0 := by linarith
  exact (mul_eq_zero.mp h).resolve_left (by positivity)

#print axioms cover_integral
#print axioms common_mass
#print axioms conditional_extension
#print axioms shape_independence
#print axioms increasing_signal
#print axioms atom_difference
#print axioms aggregate_difference
#print axioms release_from_cover
#print axioms release_from_pair
#print axioms pair_error
#print axioms strictly_inward
#print axioms release_and_orbit
#print axioms no_release

end ObserverMonopole
