-- Check from the RER root:
--   (cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/premises/field_directions/PortNormal.lean)
--
-- Two algebraic steps behind the port-vector readout of a receiver with three gateways. Both take their
-- physical inputs as hypotheses: the closed face chart (`D * C = 0`) and the Gauss budget (the gateway
-- readings sum to the owner's charge reading). Neither statement models a registered operation, a chart,
-- a level or a port chart.
import Mathlib.Data.Matrix.Mul
import Mathlib.Algebra.Module.LinearMap.Defs
import Mathlib.Tactic.FinCases

namespace ReciprocalSeam.PortNormal

/-- A receiver turns the outward readings `w s` on its gateway slots into the vector
`∑ s, w s • u s` with the port vectors `u s`. If a linear functional `n` takes one value `c` on
every port vector, the value of `n` on the readout is `c` times the sum of the readings. -/
theorem normal_component_eq {R V ι : Type*} [CommRing R] [AddCommGroup V] [Module R V] [Fintype ι]
    (n : V →ₗ[R] R) (u : ι → V) (c : R) (hc : ∀ s, n (u s) = c) (w : ι → R) :
    n (∑ s, w s • u s) = c * ∑ s, w s := by
  simp [map_sum, hc, Finset.mul_sum, mul_comm]

/-- A functional that vanishes on the two edges of the triangle of port positions (the normal of
their plane) takes one value on all three ports. -/
theorem normal_constant_on_ports {R V : Type*} [CommRing R] [AddCommGroup V] [Module R V]
    (n : V →ₗ[R] R) (u : Fin 3 → V) (h1 : n (u 1 - u 0) = 0) (h2 : n (u 2 - u 0) = 0) :
    ∀ s, n (u s) = n (u 0) := by
  intro s
  fin_cases s
  · rfl
  · simpa [map_sub, sub_eq_zero] using h1
  · simpa [map_sub, sub_eq_zero] using h2

/-- The case without a current (`J = 0`) of `preserves_budget` in
`row_01/seam_field/SeamField.lean`: when every face closes (`D * C = 0`, a hypothesis), a face step
`E ↦ E + C * b` leaves every owner's gateway sum `D * E` unchanged. -/
theorem face_step_keeps_gateway_sum {V L F R : Type*} [Fintype L] [Fintype F] [Ring R]
    (D : Matrix V L R) (C : Matrix L F R) (E : Matrix L Unit R) (b : Matrix F Unit R)
    (closed : D * C = 0) : D * (E + C * b) = D * E := by
  rw [Matrix.mul_add, ← Matrix.mul_assoc, closed, Matrix.zero_mul, add_zero]

/-- Under the hypothesis `gauss` that the three gateway readings sum to `q`, the value of the
mouth-plane normal on the readout is `n (u 0) * q`. With `q` the owner's charge reading on a
preparation calibrated to `D E = ρ`, or `q = 0` for the difference of matched copies, this is the
identity `n · v = c Q` of the record. -/
theorem normal_component_of_three_gateways {R V : Type*} [CommRing R] [AddCommGroup V] [Module R V]
    (n : V →ₗ[R] R) (u : Fin 3 → V) (h1 : n (u 1 - u 0) = 0) (h2 : n (u 2 - u 0) = 0)
    (w : Fin 3 → R) (q : R) (gauss : ∑ s, w s = q) :
    n (∑ s, w s • u s) = n (u 0) * q := by
  rw [normal_component_eq n u (n (u 0)) (normal_constant_on_ports n u h1 h2) w, gauss]

end ReciprocalSeam.PortNormal

#print axioms ReciprocalSeam.PortNormal.normal_component_of_three_gateways
#print axioms ReciprocalSeam.PortNormal.face_step_keeps_gateway_sum
