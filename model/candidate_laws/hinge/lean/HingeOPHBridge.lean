import EventAlgebra.TsirelsonSaturation
import EventAlgebra.OperationalBornBridge
import Screen.SMStructureAdequacySurface
import ObserverPatchHolography.EinsteinBranch.SmallBall
import ObserverPatchHolography.EinsteinBranch.QuantitativeSmallBall

/-!
Algebraic consequences of the Hinge update and links to OPH.
The signed instrument is supplied. The quotient, structure data and ten
calibrated probe bounds are premises in the corresponding theorems.
The parity calculation checks a specified exponent. It does not construct
a spatial lift. The Bell comparison tests a common diagonal answer table.
-/

namespace HingeOPHBridge

open EventAlgebra
open EventAlgebra.TsirelsonSaturation
open OPH.SMStructureAdequacySurface

theorem hinge_chsh_exceeds_classical_diagonal_bound {ι : Type*} [Fintype ι]
    (w a₀ a₁ b₀ b₁ : ι → ℝ)
    (hw : ∀ i, 0 ≤ w i) (hsum : ∑ i, w i = 1)
    (ha₀ : ∀ i, |a₀ i| ≤ 1) (ha₁ : ∀ i, |a₁ i| ≤ 1)
    (hb₀ : ∀ i, |b₀ i| ≤ 1) (hb₁ : ∀ i, |b₁ i| ≤ 1) :
    let chsh_T : ℝ := -(-12 / 25) - (-4 / 5) - (-16 / 25) + (3 / 5)
    let chsh_herald : ℝ := 14 / 5
    chsh_T = 63 / 25 ∧
    |∑ i, w i * (a₀ i * b₀ i + a₀ i * b₁ i + a₁ i * b₀ i - a₁ i * b₁ i)| < chsh_T ∧
    |∑ i, w i * (a₀ i * b₀ i + a₀ i * b₁ i + a₁ i * b₀ i - a₁ i * b₁ i)| < chsh_herald := by
  have hdiag := diagonal_chsh_le_two w a₀ a₁ b₀ b₁ hw hsum ha₀ ha₁ hb₀ hb₁
  refine ⟨by norm_num, ?_, ?_⟩
  · linarith
  · linarith

theorem hinge_k2_kraus_completeness_and_born_law {R : Type*} [Ring R] [Algebra ℝ R]
    (A : R) (hA : A * A = 1) (x : ℝ) (hx : |x| ≤ 1) :
    ((1 / (10 : ℝ)) • ((2 + A) * (2 + A)) + (1 / (10 : ℝ)) • ((2 - A) * (2 - A)) = 1) ∧
    (1 / 10 : ℝ) ≤ (5 + 4 * x) / 10 ∧ (5 + 4 * x) / 10 ≤ 9 / 10 ∧
    (1 / 10 : ℝ) ≤ (5 - 4 * x) / 10 ∧ (5 - 4 * x) / 10 ≤ 9 / 10 ∧
    4 * ((9 / 10 : ℝ) * (1 / 10 : ℝ)) = (3 / 5 : ℝ) ^ 2 := by
  have hsum : (2 + A) * (2 + A) + (2 - A) * (2 - A) = (10 : ℝ) • (1 : R) := by
    have h1 : (2 + A) * (2 + A) + (2 - A) * (2 - A) =
        (2 : R) * 2 + (2 : R) * 2 + (A * A + A * A) := by
      simp only [add_mul, mul_add, sub_mul, mul_sub]
      abel
    rw [h1, hA, Algebra.smul_def, mul_one]
    have h2 : (2 : R) = algebraMap ℝ R 2 := (map_ofNat (algebraMap ℝ R) 2).symm
    have h1r : (1 : R) = algebraMap ℝ R 1 := (map_one (algebraMap ℝ R)).symm
    rw [h2, h1r]
    simp only [← map_mul, ← map_add]
    congr 1
    norm_num
  have hcomp : (1 / (10 : ℝ)) • ((2 + A) * (2 + A)) + (1 / (10 : ℝ)) • ((2 - A) * (2 - A)) = 1 := by
    rw [← smul_add, hsum, smul_smul, show (1 / (10 : ℝ)) * 10 = 1 by norm_num, one_smul]
  have ⟨hxlo, hxhi⟩ := abs_le.mp hx
  refine ⟨hcomp, by linarith, by linarith, by linarith, by linarith, by norm_num⟩

theorem hinge_two_step_opposite_rate (a b d x : ℝ) (ha : a ≠ 0) (hundo : a ^ 2 - b ^ 2 = d ^ 2) :
    let p_plus := (a + b * x) / (2 * a)
    let x_after_plus := (a * x + b) / (a + b * x)
    let p_minus_given_plus := (a - b * x_after_plus) / (2 * a)
    let p_minus := (a - b * x) / (2 * a)
    let x_after_minus := (a * x - b) / (a - b * x)
    let p_plus_given_minus := (a + b * x_after_minus) / (2 * a)
    (a + b * x ≠ 0 → a - b * x ≠ 0 →
      p_plus * p_minus_given_plus + p_minus * p_plus_given_minus = d ^ 2 / (2 * a ^ 2)) ∧
    ((3 : ℝ) ^ 2 / (2 * (5 : ℝ) ^ 2) = 9 / 50) ∧
    ((4 : ℝ) ^ 2 / (2 * (5 : ℝ) ^ 2) = 8 / 25) := by
  intro p_plus x_after_plus p_minus_given_plus p_minus x_after_minus p_plus_given_minus
  refine ⟨?_, by norm_num, by norm_num⟩
  intro h1 h2
  dsimp only [p_plus, x_after_plus, p_minus_given_plus, p_minus, x_after_minus, p_plus_given_minus]
  field_simp [ha, h1, h2]
  nlinarith [hundo]

theorem hinge_k1_sharp_lueders_idempotence {R : Type*} [Ring R] (A : R) (w : ℤ)
    (hA : A * A = 1) (hw : w = 1 ∨ w = -1) :
    (1 + (w : R) * A) * (1 + (w : R) * A) = 2 * (1 + (w : R) * A) ∧
    (1 : ℤ) ^ 2 - 1 = 0 ∧
    (1 + (w : ℝ) * (w : ℝ)) / 2 = 1 ∧
    (1 - (w : ℝ) * (w : ℝ)) / 2 = 0 := by
  rcases hw with rfl | rfl
  · refine ⟨?_, by norm_num, by norm_num, by norm_num⟩
    push_cast
    calc (1 + 1 * A) * (1 + 1 * A) = 1 + 2 * A + A * A := by noncomm_ring
      _ = 2 * (1 + 1 * A) := by rw [hA]; noncomm_ring
  · refine ⟨?_, by norm_num, by norm_num, by norm_num⟩
    push_cast
    calc (1 + (-1 : R) * A) * (1 + (-1 : R) * A) = 1 - 2 * A + A * A := by noncomm_ring
      _ = 2 * (1 + (-1 : R) * A) := by rw [hA]; noncomm_ring

theorem hinge_operational_born_bridge {C : Type*} {Ω : C → Type*}
    [∀ c, Fintype (Ω c)] [∀ c, DecidableEq (Ω c)] {d : ℕ}
    (W : CompleteRecordWeights C Ω) (R : CompleteRecordEffects d C Ω)
    (Q : OperationalEffectQuotient W R) :
    ∃! ρ : Matrix (Fin d) (Fin d) ℂ,
      IsState ρ ∧ ∀ (c : C) (S : Finset (Ω c)),
        recordEventWeight W c S = (bornWeight ρ (recordEventEffect R c S)).re :=
  operational_record_probabilities_unique_born W R Q

theorem hinge_installed_actuator_gauge_forcing (D : SMStructurePremiseData) :
    (D.centreDim = 1 ∧ D.simpleIdealDims = {3, 8}) ∧
    (∀ p : Fin 12, OPH.PrimitivePortDualMeasure.portDualWeight D.vertexShare D.faceWeight p = 1 / 12) ∧
    (∀ c : OPH.TraceBalancedKernel.C,
      (∀ w ∈ OPH.Z6Descent.realizedWeights, OPH.Z6Descent.phase c w = 0) ↔
        OPH.TraceBalancedKernel.tensorCharFun c = 0) ∧
    ((Finset.univ.filter fun s : Finset (ZMod 6) =>
      (0 : ZMod 6) ∈ s ∧ ∀ a ∈ s, ∀ b ∈ s, a + b ∈ s).card = 4) := by
  have h := smStructureAdequacySurface_receipt D
  exact ⟨h.1, h.2.1, h.2.2.2.2.1, h.2.2.2.2.2.1⟩

theorem hinge_hexagon_refinement_sign_law (s1 s2 s3 s4 s5 s6 : ℤ)
    (h1 : s1 * s1 = 1) (h2 : s2 * s2 = 1) (h3 : s3 * s3 = 1)
    (h4 : s4 * s4 = 1) (h5 : s5 * s5 = 1) (h6 : s6 * s6 = 1) :
    let v := s1 * s2 * s3 * s4 * s5 * s6
    let L := s1 * s2 * s3
    let R := (-s6) * (-s5) * (-s4)
    L * R = -v ∧
    (v = -1 → L = R) ∧
    (v = 1 → L + R = 0) := by
  intro v L R
  have hLR : L * R = -v := by dsimp [v, L, R]; ring
  have hL2 : L * L = 1 := by
    dsimp [L]
    calc (s1 * s2 * s3) * (s1 * s2 * s3) = (s1 * s1) * (s2 * s2) * (s3 * s3) := by ring
      _ = 1 := by rw [h1, h2, h3]; norm_num
  have hR2 : R * R = 1 := by
    dsimp [R]
    calc ((-s6) * (-s5) * (-s4)) * ((-s6) * (-s5) * (-s4))
        = (s4 * s4) * (s5 * s5) * (s6 * s6) := by ring
      _ = 1 := by rw [h4, h5, h6]; norm_num
  refine ⟨hLR, ?_, ?_⟩
  · intro hv
    have hmul : L * R = 1 := by rw [hLR, hv]; norm_num
    have hsq : (L - R) ^ 2 = 0 := by nlinarith [hL2, hR2, hmul]
    have hsub : L - R = 0 := sq_eq_zero_iff.mp hsq
    linarith
  · intro hv
    have hmul : L * R = -1 := by rw [hLR, hv]
    have hsq : (L + R) ^ 2 = 0 := by nlinarith [hL2, hR2, hmul]
    exact sq_eq_zero_iff.mp hsq

theorem hinge_hemisphere_hexagon_spinor_parity (L : ℕ) :
    ((-1 : ℤ) * (1 : ℤ) ^ (5 * (4 ^ L - 1)) = -1) ∧
    (1 ≤ L → (-1 : ℤ) * (-1 : ℤ) ^ (5 * (4 ^ L - 1)) = 1) := by
  refine ⟨by simp, ?_⟩
  intro hL
  obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le' hL
  have h4 : 4 ^ (k + 1) = 4 * 4 ^ k := by ring
  have hpos : 1 ≤ 4 ^ k := Nat.one_le_pow k 4 (by decide)
  have hodd : 5 * (4 ^ (k + 1) - 1) = 2 * (10 * 4 ^ k - 3) + 1 := by omega
  rw [hodd, pow_add, pow_mul]
  norm_num

theorem hinge_wave_power_conservation_exact (w1 w2 w3 s1 s2 s3 : ℝ)
    (hs1 : s1 ^ 2 = 1) (hs2 : s2 ^ 2 = 1) (hs3 : s3 ^ 2 = 1) :
    let S := w1 + w2 + w3
    let o1 := s1 * (2 * S - 3 * w1) / 3
    let o2 := s2 * (2 * S - 3 * w2) / 3
    let o3 := s3 * (2 * S - 3 * w3) / 3
    o1 ^ 2 + o2 ^ 2 + o3 ^ 2 = w1 ^ 2 + w2 ^ 2 + w3 ^ 2 := by
  dsimp only
  have h1 : (s1 * (2 * (w1 + w2 + w3) - 3 * w1) / 3) ^ 2 =
      s1 ^ 2 * (2 * (w1 + w2 + w3) - 3 * w1) ^ 2 / 9 := by ring
  have h2 : (s2 * (2 * (w1 + w2 + w3) - 3 * w2) / 3) ^ 2 =
      s2 ^ 2 * (2 * (w1 + w2 + w3) - 3 * w2) ^ 2 / 9 := by ring
  have h3 : (s3 * (2 * (w1 + w2 + w3) - 3 * w3) / 3) ^ 2 =
      s3 ^ 2 * (2 * (w1 + w2 + w3) - 3 * w3) ^ 2 / 9 := by ring
  rw [h1, h2, h3, hs1, hs2, hs3]
  ring

theorem hinge_lane_parity_mod2_invariance (w1 w2 w3 s : ℤ) (hs : s = 1 ∨ s = -1) :
    (s * (2 * (w1 + w2 + w3) - 3 * w1)) % 2 = w1 % 2 := by
  rcases hs with rfl | rfl <;> omega

theorem hinge_ten_frame_small_ball_bridge
    (G T : OPH.EinsteinBranch.Mat 3)
    (hG : ∀ i j, G i j = G j i) (hT : ∀ i j, T i j = T j i)
    (s a : Fin 10 → ℝ) (Λ η ℓ eb ea es : ℝ)
    (hη : 0 < η) (hℓ : 0 < ℓ) (heb : 0 ≤ eb) (hea : 0 ≤ ea) (hes : 0 ≤ es)
    (hb : ∀ r, |s r - 2 * Real.pi * OPH.EinsteinBranch.Quantitative.coefficient ℓ *
        OPH.EinsteinBranch.quadOf T (OPH.EinsteinBranch.Quantitative.probes r)| ≤ eb)
    (ha : ∀ r, |a r + OPH.EinsteinBranch.Quantitative.coefficient ℓ *
        (OPH.EinsteinBranch.quadOf G (OPH.EinsteinBranch.Quantitative.probes r) - Λ)| ≤ ea)
    (hs : ∀ r, |s r + η * a r| ≤ es) (i j : Fin 4) :
    |OPH.EinsteinBranch.Quantitative.residual G T Λ η i j| ≤
      17 / 8 * ((eb + η * ea + es) /
        (η * OPH.EinsteinBranch.Quantitative.coefficient ℓ)) :=
  OPH.EinsteinBranch.Quantitative.small_ball_tensor_bound
    G T hG hT s a Λ η ℓ eb ea es hη hℓ heb hea hes hb ha hs i j

end HingeOPHBridge

#print axioms HingeOPHBridge.hinge_chsh_exceeds_classical_diagonal_bound
#print axioms HingeOPHBridge.hinge_k2_kraus_completeness_and_born_law
#print axioms HingeOPHBridge.hinge_two_step_opposite_rate
#print axioms HingeOPHBridge.hinge_k1_sharp_lueders_idempotence
#print axioms HingeOPHBridge.hinge_operational_born_bridge
#print axioms HingeOPHBridge.hinge_installed_actuator_gauge_forcing
#print axioms HingeOPHBridge.hinge_hexagon_refinement_sign_law
#print axioms HingeOPHBridge.hinge_hemisphere_hexagon_spinor_parity
#print axioms HingeOPHBridge.hinge_wave_power_conservation_exact
#print axioms HingeOPHBridge.hinge_lane_parity_mod2_invariance
#print axioms HingeOPHBridge.hinge_ten_frame_small_ball_bridge
