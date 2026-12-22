import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry
import ObserverPatchHolography.EinsteinBranch.StationarityReadout

open scoped BigOperators Topology
open Filter
namespace MamenasVisser.RegionalCapacity

noncomputable def bitEntropy (s : ℝ) := -s*Real.log s-(1-s)*Real.log (1-s)

/-- Equal-probability binary challenges give a uniform answer marginal.
Their two conditional binary entropies both equal h(s). -/
theorem ideal_binary_information (s : ℝ) :
    bitEntropy (1/2) - (bitEntropy s + bitEntropy (1-s))/2 =
    Real.log 2 - bitEntropy s := by
  have hs : bitEntropy (1-s)=bitEntropy s := by
    unfold bitEntropy
    rw [show 1-(1-s)=s by ring]
    ring
  have hh : bitEntropy (1/2)=Real.log 2 := by
    unfold bitEntropy
    rw [show (1:ℝ)-1/2=1/2 by norm_num,
        Real.log_div (by norm_num : (1:ℝ) ≠ 0) (by norm_num : (2:ℝ) ≠ 0),
        Real.log_one]
    ring
  rw [hs, hh]; ring

/-- Scalar tangent inequality, also valid on a null eigenvalue of rho. -/
theorem log_lower (a b : ℝ) (ha : 0 ≤ a) (hb : 0 < b) :
    a-b ≤ a*(Real.log a-Real.log b) := by
  rcases eq_or_lt_of_le ha with h | h
  · rw [← h]; simp [hb.le]
  have ineq := Real.log_le_sub_one_of_pos (div_pos hb h)
  rw [Real.log_div hb.ne' h.ne'] at ineq
  have bnd := mul_le_mul_of_nonneg_left ineq h.le
  have red : a*(b/a-1)=b-a := by field_simp [h.ne']
  rw [red] at bnd
  linarith

/-- Finite Klein inequality in two eigenbases. Their squared overlaps have
unit row and column sums, including fully noncommuting density matrices. -/
theorem spectral_kl_nonneg {ι : Type*} [Fintype ι]
    (p r : ι → ℝ) (w : ι → ι → ℝ)
    (hp : ∀ i, 0 ≤ p i) (hr : ∀ j, 0 < r j) (hw : ∀ i j, 0 ≤ w i j)
    (rows : ∀ i, ∑ j, w i j = 1) (cols : ∀ j, ∑ i, w i j = 1)
    (mass : ∑ i, p i = ∑ j, r j) :
    0 ≤ ∑ i, ∑ j, w i j * (p i*(Real.log (p i)-Real.log (r j))) := by
  have lower := Finset.sum_le_sum (s := Finset.univ) fun i _ =>
    Finset.sum_le_sum (s := Finset.univ) fun j _ =>
      mul_le_mul_of_nonneg_left (log_lower (p i) (r j) (hp i) (hr j)) (hw i j)
  have xp : ∑ i, ∑ j, w i j * p i = ∑ i, p i := by
    simp_rw [← Finset.sum_mul, rows, one_mul]
  have xr : ∑ i, ∑ j, w i j * r j = ∑ j, r j := by
    rw [Finset.sum_comm]
    simp_rw [← Finset.sum_mul, cols, one_mul]
  simp_rw [mul_sub, Finset.sum_sub_distrib] at lower
  rw [xp,xr,mass,sub_self] at lower
  simpa only [mul_sub,Finset.sum_sub_distrib] using lower

/-- For a product of locally triplet-isotropic reference stocks, the cross
entropy has one local binary entropy and log 3 per port. -/
theorem local_cross_entropy (s : ℝ) (hs : 0 < s) (ht : 0 < 1-s) :
  -s*Real.log (s/3) - (1-s)*Real.log ((1-s)/3)=bitEntropy s + Real.log 3 := by
  unfold bitEntropy
  rw [Real.log_div hs.ne' (by norm_num), Real.log_div ht.ne' (by norm_num)]
  ring

theorem capacity_gap {ι : Type*} [Fintype ι] (s : ι → ℝ) (S D : ℝ)
    (gap : D=(∑ i, (bitEntropy (s i) + Real.log 3))-S) :
    S + ∑ i, (Real.log 2-bitEntropy (s i)) =
    (Fintype.card ι:ℝ)*Real.log 6 - D := by
  rw [gap, show Real.log (6:ℝ)=Real.log 2+Real.log 3 by
    rw [← Real.log_mul (by norm_num : (2:ℝ) ≠ 0) (by norm_num : (3:ℝ) ≠ 0)]; norm_num]
  simp_rw [Finset.sum_add_distrib,Finset.sum_sub_distrib]
  simp only [Finset.sum_const,Finset.card_univ, nsmul_eq_mul]
  ring

/-- For full joint sector words H is the joint tag entropy. Every word
has 3^n unresolved triplet-polarization states. This accounts for the
correlation missed by a sum of independent binary capacities. -/
theorem joint_capacity_gap (n H S D : ℝ)
    (gap : D=H+n*Real.log 3-S) :
    S+(n*Real.log 2-H)=n*Real.log 6-D := by
  rw [gap, show Real.log (6:ℝ)=Real.log 2+Real.log 3 by
    rw [← Real.log_mul (by norm_num : (2:ℝ) ≠ 0) (by norm_num : (3:ℝ) ≠ 0)]; norm_num]
  ring

theorem marginal_pair_gap (h₀ h₁ hpair : ℝ) :
    (2*Real.log 2-hpair)-((Real.log 2-h₀)+(Real.log 2-h₁)) = h₀+h₁-hpair := by ring

/-- Specialize the public finite stationarity implication at the independently
measured unit information price; the volume path is kept arbitrary. -/
theorem regional_stationarity (V S C : ℝ → ℝ) (limit dS dC : ℝ)
    (fixed : ∀ᶠ t in 𝓝 (0:ℝ), V t=V 0)
    (bound : ∀ t, S t+C t ≤ limit) (saturated : S 0+C 0=limit)
    (hs : HasDerivAt S dS 0) (hc : HasDerivAt C dC 0) : dS+dC=0 := by
  have h := OPH.EinsteinBranch.StationarityReadout.saturated_ceiling_on_fixed_volume_path
    V S C (fun _ => limit) 1 dS dC fixed
    (Filter.Eventually.of_forall (fun t => by simpa using bound t))
    (by simpa using saturated) hs hc
  simpa using h

end MamenasVisser.RegionalCapacity
assert_no_sorry MamenasVisser.RegionalCapacity.ideal_binary_information
assert_no_sorry MamenasVisser.RegionalCapacity.log_lower
assert_no_sorry MamenasVisser.RegionalCapacity.spectral_kl_nonneg
assert_no_sorry MamenasVisser.RegionalCapacity.local_cross_entropy
assert_no_sorry MamenasVisser.RegionalCapacity.capacity_gap
assert_no_sorry MamenasVisser.RegionalCapacity.joint_capacity_gap
assert_no_sorry MamenasVisser.RegionalCapacity.marginal_pair_gap
assert_no_sorry MamenasVisser.RegionalCapacity.regional_stationarity
