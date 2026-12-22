import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry
import ObserverPatchHolography.EinsteinBranch.DarkSector

namespace MV.ConservedCollar
open Matrix Filter Topology
open scoped Matrix
open OPH.EinsteinBranch

/-- The Cartesian spin-zero pair meter on two identical pure stocks. -/
noncomputable def marker {ι : Type*} [Fintype ι] (z : ι → ℂ) : ℝ :=
  Complex.normSq (dotProduct z z)

/-- Ordinary transpose, rather than conjugate transpose, is the feature of a
real orthogonal native rotation in the complex triplet representation. -/
theorem orthogonal_keeps_marker {ι : Type*} [Fintype ι] [DecidableEq ι]
    (R : Matrix ι ι ℂ) (hR : R.transpose * R = 1) (z : ι → ℂ) :
    marker (R.mulVec z) = marker z := by
  unfold marker
  congr 1
  rw [Matrix.dotProduct_mulVec, Matrix.vecMul_mulVec]
  rw [hR]
  simp

/-- Any number of conditional service words, including holds. -/
theorem history_keeps_marker {ι : Type*} [Fintype ι] [DecidableEq ι]
    (word : List (Matrix ι ι ℂ)) (h : ∀ R ∈ word, R.transpose * R = 1) (z : ι → ℂ) :
    marker (word.foldl (fun x R => R.mulVec x) z) = marker z := by
  induction word generalizing z with
  | nil => rfl
  | cons M tail ih =>
    simp only [List.foldl_cons]
    rw [ih (fun R hr => h R (List.mem_cons_of_mem _ hr))]
    exact orthogonal_keeps_marker M (h M (by simp)) z

/-- The same Gibbs collar word at registration is now recovered from a
product of two locally conserved polarization tags. -/
theorem regional_conservation {ι : Type*} [Fintype ι] {A B X Y : ι → ℝ}
    (p : ∀ i, A i = X i) (q : ∀ i, B i = Y i) (s : Finset ι) (cal : ℝ) :
    (∑ i ∈ s, -cal * (A i * B i)) = ∑ i ∈ s, -cal * (X i * Y i) := by
  exact Finset.sum_congr rfl (fun i _ => by rw [p i, q i])

/-- For the two enrolment bands the middle-marginal transfer is negative. -/
theorem transfer_collar (cal t p : ℝ) :
    -cal * (p-t) - (-cal * (p+t)) = 2*t*cal := by ring

/-- A measured constant extensive tag supplies the conserved scalar in the
public cold-dilution theorem for any separately supplied positive scale family. -/
theorem conserved_tag_density (Q : ℝ) (a : ℕ → ℝ) (ha : ∀ n, 0 < a n) (n : ℕ) :
    comovingDensity (⟨Q, a, ha⟩ : ComovingCharge) n * a n ^ 3 = Q :=
  comovingDensity_mul_scale_cubed ⟨Q,a,ha⟩ n

/-- A fixed bounded single-stock-per-port effect with geometrically dying
contrast cannot read the positive conserved difference uniformly in age. -/
theorem no_constant_response {gap budget r : ℝ} (hgap : 0 < gap)
    (hr : 0 ≤ r) (hr' : r < 1) (measurement : ∀ k : ℕ, gap ≤ budget*r^k) : False := by
  have conv : Tendsto (fun k : ℕ => budget*r^k) atTop (𝓝 0) := by
    simpa using (tendsto_const_nhds (x := budget)).mul (tendsto_pow_atTop_nhds_zero_of_lt_one hr hr')
  have : gap ≤ 0 := ge_of_tendsto conv (Eventually.of_forall measurement)
  linarith

/-- Energy and pressure on an isotropic comoving volume step. Once the
ordinary rest-energy readings are calibrated, this is a sufficient finite
attractive-sign test at twice the starting proper volume. -/
theorem active_at_double_volume {E₀ E₁ V p : ℝ} (hV : 0 < V)
    (firstLaw : E₁ - E₀ = -p*V) :
    (0 < E₀/V + 3*p) ↔ 3*E₁ < 4*E₀ := by
  have h : (E₀/V + 3*p)*V = 4*E₀-3*E₁ := by
    field_simp
    linarith [firstLaw]
  constructor
  · intro pos
    have := mul_pos pos hV
    linarith
  · intro bound
    have : 0 < (E₀/V + 3*p)*V := by linarith
    exact pos_of_mul_pos_left this hV.le

/-- A constant and an affine energy both have a conserved tag and the same
positive ordinary price at V=1. Both satisfy the finite first law for every
volume pair and |p| ≤ rho for every positive volume, but their active signs
at V=1 are opposite. -/
theorem two_conserved_completions {Q : ℝ} (hq : 0 < Q) :
    (∀ u v : ℝ, (Q-Q) + 0*(v-u) = 0 ∧
      (Q*(1+2*(v-1)/3)-Q*(1+2*(u-1)/3))+(-2*Q/3)*(v-u)=0) ∧
    (∀ v : ℝ, 0 < v → |-(2*Q/3)| ≤ Q*(1+2*(v-1)/3)/v) ∧
    Q* (1+2*((1:ℝ)-1)/3) = Q ∧ 0 < Q + 3*0 ∧ Q + 3*(-2*Q/3) < 0 := by
  constructor
  · intro u v
    constructor <;> ring
  constructor
  · intro v hv
    rw [abs_of_nonpos (by linarith : -(2*Q/3) ≤ 0), le_div_iff₀ hv]
    nlinarith
  · constructor
    · ring
    constructor <;> linarith

/-- In the Cartesian triplet a middle line can be chosen real. Every
calibrated native signed generator is i times a real skew matrix. The
quadratic form therefore vanishes on that material at any orientation. -/
theorem real_line_signed_energy {ι : Type*} [Fintype ι]
    (A : Matrix ι ι ℝ) (skew : A.transpose = -A) (z : ι → ℝ) :
    dotProduct z (A.mulVec z) = 0 := by
  have h : dotProduct z (A.mulVec z) = -(dotProduct z (A.mulVec z)) := calc
    _ = dotProduct (Matrix.vecMul z A) z := Matrix.dotProduct_mulVec z A z
    _ = dotProduct z (A.transpose.mulVec z) := by
      rw [Matrix.mulVec_transpose]
      exact dotProduct_comm _ _
    _ = _ := by rw [skew, Matrix.neg_mulVec, dotProduct_neg]
  linarith

assert_no_sorry real_line_signed_energy
assert_no_sorry active_at_double_volume
assert_no_sorry two_conserved_completions
assert_no_sorry orthogonal_keeps_marker
assert_no_sorry history_keeps_marker
assert_no_sorry regional_conservation
assert_no_sorry transfer_collar
assert_no_sorry conserved_tag_density
assert_no_sorry no_constant_response

end MV.ConservedCollar
