import Mathlib.Data.Complex.Basic
import Mathlib.Data.Fintype.Prod
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset

/-! The Bell complement subtracts the scalar-identity component of each
vectorized Kraus matrix. A vanishing sum of its Born weights forces every
matrix to be that scalar identity on the entire joint input sector. -/

namespace ReciprocalSeam.AddressReturn

/-- The common maximally entangled input identifies the two-site code with
a single finite basis (25 values for a pair of full five-level stocks).
For the double-Bell projector, c k is tr(K k) divided by this dimension.
The sum below is the rejection probability times the input dimension.
Indexing the whole tensor product retains both off-diagonal coherences. -/
theorem zero_rejection_forces_scalar {Branch Basis : Type*}
    [Fintype Branch] [Fintype Basis] [DecidableEq Basis]
    (K : Branch → Basis → Basis → ℂ) (c : Branch → ℂ)
    (noReject : ∑ t : Branch × Basis × Basis,
        Complex.normSq (K t.1 t.2.1 t.2.2 - (if t.2.1 = t.2.2 then c t.1 else 0)) = 0) :
    ∀ k i j, K k i j = (if i = j then c k else 0) := by
  intro k i j
  have h := (Finset.sum_eq_zero_iff_of_nonneg
    (fun (t : Branch × Basis × Basis) _ => Complex.normSq_nonneg
      (K t.1 t.2.1 t.2.2 - (if t.2.1 = t.2.2 then c t.1 else 0)))).1
      noReject (k, i, j) (Finset.mem_univ _)
  exact sub_eq_zero.mp (Complex.normSq_eq_zero.mp h)

/-- A normalized scalar Kraus family restores each matrix entry, including
entries carrying a spectator index. -/
theorem scalar_channel_restores {Branch : Type*} [Fintype Branch]
    (c : Branch → ℂ) (z : ℂ) (normalized : ∑ k, c k * star (c k) = 1) :
    ∑ k, c k * z * star (c k) = z := by
  simp_rw [mul_right_comm (c _) z]
  rw [← Finset.sum_mul, normalized, one_mul]

end ReciprocalSeam.AddressReturn
