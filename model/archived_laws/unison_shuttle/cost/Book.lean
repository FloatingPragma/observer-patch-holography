import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Signed work in a finite group of tracks.

Take work positive into the electric channel, and other input positive
into the group. Each internal payment appears on both ends of one edge.
The labels slow and fast distinguish groups with and without extra moves,
respectively. No travel speed is needed.
Membership, the local balance, the energy unit and empty closure are
hypotheses to check on records.
-/

namespace Shuttle.Book

/-- Internal transfers cancel on any finite graph. On a graph ordered
by local events, an edge can carry rest, kinetic or stored energy to
a later event. Edges crossing the group boundary belong in input or work. -/
theorem aggregate {ι : Type*} (nodes : Finset ι) (opening final input work : ι → ℝ)
    (pay : ι → ι → ℝ)
    (localBalance : ∀ i ∈ nodes, final i + work i + ∑ j ∈ nodes, pay i j =
        opening i + input i + ∑ j ∈ nodes, pay j i) :
    (∑ i ∈ nodes, work i) = (∑ i ∈ nodes, opening i) + (∑ i ∈ nodes, input i)
      - (∑ i ∈ nodes, final i) := by
  have h := Finset.sum_congr (rfl : nodes = nodes) localBalance
  simp only [Finset.sum_add_distrib] at h
  have cancel : (∑ i ∈ nodes, ∑ j ∈ nodes, pay i j) =
      (∑ j ∈ nodes, ∑ i ∈ nodes, pay i j) := Finset.sum_comm
  linarith

/-- Exactly k initial charges of each sign. No remaining particle
or uncounted storage at the final cut. The two masses can differ. -/
theorem closed {ι : Type*} (nodes : Finset ι) (plus minus : ι → ℕ)
    (final input work : ι → ℝ) (pay : ι → ι → ℝ)
    (k : ℕ) (mPlus mMinus : ℝ)
    (positives : ∑ i ∈ nodes, plus i = k)
    (negatives : ∑ i ∈ nodes, minus i = k)
    (empty : ∑ i ∈ nodes, final i = 0)
    (localBalance : ∀ i ∈ nodes, final i + work i + ∑ j ∈ nodes, pay i j =
        (plus i*mPlus + minus i*mMinus) + input i + ∑ j ∈ nodes, pay j i) :
    (∑ i ∈ nodes, work i) = k*(mPlus+mMinus) + ∑ i ∈ nodes, input i := by
  have h := aggregate nodes (fun i => plus i*mPlus + minus i*mMinus)
    final input work pay localBalance
  rw [Finset.sum_add_distrib, ← Finset.sum_mul, ← Finset.sum_mul,
      ← Nat.cast_sum, ← Nat.cast_sum, positives, negatives, empty] at h
  linarith

/-- Normalize by the initial number of pairs before comparing groups. -/
theorem contrast (slow fast : ℕ) (hs : 0 < (slow : ℝ)) (hf : 0 < (fast : ℝ))
    (mPlus mMinus Ws Wf Is Ifast : ℝ)
    (s : Ws = slow*(mPlus+mMinus) + Is)
    (f : Wf = fast*(mPlus+mMinus) + Ifast) :
    Ws/slow - Wf/fast = Is/slow - Ifast/fast := by
  rw [s, f, add_div, add_div, mul_div_cancel_left₀ _ hs.ne',
    mul_div_cancel_left₀ _ hf.ne']
  linarith

/-- A signed lower limit on work per pair transfers without fitting either mass. -/
theorem gap (slow fast : ℕ) (Ws Wf Is Ifast D : ℝ)
    (same : Ws/slow - Wf/fast = Is/slow - Ifast/fast)
    (measured : D ≤ Ws/slow - Wf/fast) : D ≤ Is/slow - Ifast/fast := by
  rw [← same]
  exact measured

/-- If the slow group had no net inward supply, a positive gap forces
an export from the fast group. With residual storage the effective
input here is net input minus that residual. -/
theorem outward (slow fast : ℕ) (hf : 0 < (fast : ℝ)) (Is Ifast D : ℝ)
    (noSupply : Is ≤ 0) (difference : D ≤ Is/slow - Ifast/fast) :
    fast*D ≤ -Ifast := by
  have h := div_nonpos_of_nonpos_of_nonneg noSupply (Nat.cast_nonneg slow : 0 ≤ (slow : ℝ))
  have bound : D ≤ -Ifast/fast := by
    rw [neg_div]
    linarith
  rw [mul_comm]
  exact (le_div_iff₀ hf).mp bound

/-- Apply on the event that both endpoint lower bounds hold together.
The same convex weight must be used for all the terms of the contrast. -/
theorem mixture (u X Y D : ℝ) (lo : 0 ≤ u) (hi : u ≤ 1)
    (first : D ≤ X) (mid : D ≤ Y) : D ≤ (1-u)*X + u*Y := by
  have a := mul_le_mul_of_nonneg_left first (sub_nonneg.mpr hi)
  have b := mul_le_mul_of_nonneg_left mid lo
  linarith

/-- Use a mean lower bound only on the mean. W is already normalized
within each start. A and B are the corresponding net inputs per pair.
The second conclusion requires no inward supply to the extra-move
groups on average. No equality between masses across starts is needed. -/
theorem panel {ι : Type*} (starts : Finset ι) (W A B : ι → ℝ) (D : ℝ)
    (paired : ∀ i ∈ starts, W i = A i - B i)
    (measured : starts.card*D ≤ ∑ i ∈ starts, W i) :
    starts.card*D ≤ (∑ i ∈ starts, A i) - (∑ i ∈ starts, B i) ∧
    ((∑ i ∈ starts, A i) ≤ 0 → starts.card*D ≤ -(∑ i ∈ starts, B i)) := by
  have h := Finset.sum_congr (rfl : starts = starts) paired
  rw [Finset.sum_sub_distrib] at h
  exact ⟨by linarith, by intro noSupply; linarith⟩

assert_no_sorry aggregate
assert_no_sorry closed
assert_no_sorry contrast
assert_no_sorry gap
assert_no_sorry mixture
assert_no_sorry panel
assert_no_sorry outward
#print axioms closed
#print axioms contrast
#print axioms outward
#print axioms panel

end Shuttle.Book
