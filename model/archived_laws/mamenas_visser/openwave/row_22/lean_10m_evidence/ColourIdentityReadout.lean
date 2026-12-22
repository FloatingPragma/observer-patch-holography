import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Data.Complex.Basic
import Mathlib.Tactic

namespace OPH.MamenasVisser.ColourIdentityReadout

abbrev Triplet := Matrix (Fin 3) (Fin 3) ℝ

noncomputable def polarization (ρ : Triplet) : Triplet := ρ - (1 / 3 : ℝ) • 1

/-- For two trace-one preparations the collision reader can operate entirely on
the two traceless polarization tensors. This includes its sign probability and
the terminal comparison against a calibrated fixed reference. -/
theorem same_collision_weight (ρ σ : Triplet) (hρ : ρ.trace = 1) (hσ : σ.trace = 1) :
    (ρ * σ).trace = 1 / 3 + (polarization ρ * polarization σ).trace := by
  simp only [polarization, sub_mul, mul_sub, Matrix.smul_mul, Matrix.mul_smul,
    Matrix.one_mul, Matrix.mul_one, Matrix.trace_sub, Matrix.trace_smul,
    hρ, hσ, Matrix.trace_one, Fintype.card_fin, smul_eq_mul]
  ring

/-- Every booked orthogonal turn updates the same tensor by conjugation. -/
theorem booked_turn (U ρ : Triplet) (hU : U * U.transpose = 1) :
    polarization (U * ρ * U.transpose) = U * polarization ρ * U.transpose := by
  simp [polarization, mul_sub, sub_mul, hU]

/-- A unit-modulus phase carried by a complex triplet, including either nontrivial
colour-centre character, cancels in its projected observer readings. -/
theorem same_outer_phase (u : ℂ) (hu : u * star u = 1) (v : Fin 3 → ℂ) (i j : Fin 3) :
    (u * v i) * star (u * v j) = v i * star (v j) := by
  rw [star_mul]
  calc
    _ = (u * star u) * (v i * star (v j)) := by ring
    _ = _ := by rw [hu, one_mul]

end OPH.MamenasVisser.ColourIdentityReadout
