import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! The scalar part of the circulation comparison. Fluxes are divided by
the square root of face area. Use the two-face shear identity first.
The preparation, translations, tilt and measured first moments are hypotheses. -/

namespace ReciprocalSeam.JointField.Neighbour

noncomputable section
variable {I F : Type*} [Fintype I] [Fintype F]

def price (x : I → ℝ) (p r : F → ℝ) : ℝ :=
  (∑ i, x i ^ 2) + ∑ j, (p j ^ 2 - p j * r j)

/-- The electric term on a changing link drops out when it receives no pulse.
Here x and y are the pre-contact and pre-magnetic electric means. -/
theorem electric (x y d : I → ℝ) (sep : ∀ i, d i * (y i - x i) = 0) :
    (∑ i, (y i + d i)^2) - (∑ i, (x i + d i)^2)
      = (∑ i, y i ^ 2) - (∑ i, x i ^ 2) := by
  rw [← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro i _
  linarith only [sep i]

/-- The last argument of price changes sign through the magnetic shear.
An arbitrary unperturbed flux q drops out of the half-tilt difference. -/
theorem difference (x y d : I → ℝ) (p q r w c : F → ℝ) (z : ℝ)
    (sep : ∀ i, d i * (y i - x i) = 0) :
    (price (fun i => y i + d i) (fun j => q j - w j/2)
       (fun j => -(r j + c j * z + w j)) -
     price (fun i => x i + d i) (fun j => p j + w j/2)
       (fun j => r j + w j)) -
    (price y q (fun j => -(r j + c j * z)) - price x p r) =
    -z/2 * ∑ j, c j * w j := by
  have flux :
      ((∑ j, ((q j - w j/2)^2 - (q j - w j/2) * -(r j + c j*z + w j))) -
       (∑ j, ((p j + w j/2)^2 - (p j + w j/2) * (r j + w j)))) -
      ((∑ j, (q j^2 - q j * -(r j + c j*z))) -
       (∑ j, (p j^2 - p j * r j))) = -z/2 * ∑ j, c j * w j := by
    rw [← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib,
        ← Finset.sum_sub_distrib, Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro j _
    ring
  unfold price
  linarith only [flux, electric x y d sep]

/-- A bounded correction cannot absorb a mean difference greater than
twice its width. P and N are the changes of the field price on ± drives. -/
theorem width (P N a b c d L : ℝ)
    (ha : a ≤ L) (hb : 0 ≤ b) (hc : 0 ≤ c) (hd : d ≤ L)
    (pos : P + b - a = 0) (neg : N + d - c = 0) : (P-N)/2 ≤ L := by
  linarith

end
end ReciprocalSeam.JointField.Neighbour
