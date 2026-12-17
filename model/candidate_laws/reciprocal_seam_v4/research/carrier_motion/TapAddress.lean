import Mathlib.Data.Matrix.Mul
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! A charge address read on one electric link. The coefficient and
partition checks for the two finite rings are in tap_address.py. -/
namespace ReciprocalSeamV4.TapAddress

open Matrix

variable {Site Edge Face RingSlot : Type*}
variable [Fintype Site] [Fintype Edge] [Fintype Face] [Fintype RingSlot]
variable {R : Type*} [CommRing R]

/-- The weighted face curl equals the difference of two site labels.
The edge reading includes every intervening free field increment. -/
theorem destination [DecidableEq Site] (B : Matrix Edge Site R)
    (C : Matrix Edge Face R) (phi : Site → R) (beta : Face → R)
    (e : Edge → R) (a b : Site)
    (witness : C *ᵥ beta = B *ᵥ phi)
    (charge : Bᵀ *ᵥ e = Pi.single a 1 - Pi.single b 1) :
    beta ⬝ᵥ (Cᵀ *ᵥ e) = phi a - phi b := by
  rw [dotProduct_mulVec, ← mulVec_transpose, transpose_transpose, witness,
    dotProduct_comm, dotProduct_mulVec, ← mulVec_transpose, charge,
    sub_dotProduct]
  simp

omit [Fintype Site] in
/-- Any supported circulation leaves the charge reading invariant. -/
theorem free (B : Matrix Edge Site R) (C : Matrix Edge Face R)
    (e : Edge → R) (f : Face → R) (closed : Bᵀ * C = 0) :
    Bᵀ *ᵥ (e + C *ᵥ f) = Bᵀ *ᵥ e := by
  rw [mulVec_add, mulVec_mulVec, closed]
  simp

/-- The coefficients of a scalar history need only solve this checked
matrix equation. Division by an arbitrary nonzero element is unnecessary. -/
theorem read (K : Matrix RingSlot Face R) (w : RingSlot → R)
    (beta q : Face → R) (solve : Kᵀ *ᵥ w = beta) :
    w ⬝ᵥ (K *ᵥ q) = beta ⬝ᵥ q := by
  rw [dotProduct_mulVec, ← mulVec_transpose, solve]

/-- Iterate a centred second difference on a discrete wave. Coordinates
one through d retain the sum-zero face information. -/
theorem difference (K : Matrix Face Face R) (q : ℤ → Face → R)
    (wave : ∀ t, (q t + q t) - q (t-1) - q (t+1) = K *ᵥ q t)
    (h : Face → R) (t : ℤ) :
    h ⬝ᵥ q t + h ⬝ᵥ q t - h ⬝ᵥ q (t-1) - h ⬝ᵥ q (t+1) =
        (Kᵀ *ᵥ h) ⬝ᵥ q t := by
  rw [← dotProduct_add, ← dotProduct_sub, ← dotProduct_sub,
    wave, dotProduct_mulVec, mulVec_transpose]

omit [Fintype Site] in
/-- If the codes agree exactly on bridge classes, a recovered reading
has precisely the announced ambiguity. -/
theorem fibre {A : Type*} (p : Site → R) (label : Site → A)
    (partition : ∀ i j, p i = p j ↔ label i = label j)
    (a i j : Site) :
    p a - p i = p a - p j ↔ label i = label j := by
  rw [sub_right_inj, partition]

/-- Two admissible values inside one reading's error radius cannot be
separated by more than twice the radius. -/
theorem resolved (y a b r : ℝ) (sep : 2*r < |a-b|)
    (ha : |a-y| ≤ r) (hb : |b-y| ≤ r) : False := by
  have aa := abs_le.mp ha
  have bb := abs_le.mp hb
  have h : |a-b| ≤ 2*r := by
    rw [abs_le]
    constructor <;> linarith [aa.1, aa.2, bb.1, bb.2]
  exact (not_lt_of_ge h) sep

assert_no_sorry destination
assert_no_sorry free
assert_no_sorry read
assert_no_sorry difference
assert_no_sorry fibre
assert_no_sorry resolved

end ReciprocalSeamV4.TapAddress
