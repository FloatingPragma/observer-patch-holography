import Geometry.MassShellKinematics

/-! Missing products of a tagged decay. Energy and charge refer to the
same outgoing products. For an invariant-gap test use the residual's
rest frame. A lower mass floor on charged products then implies the
energy floor in that frame by the future mass shell. -/
namespace OPH.NeutralEjecta

open OPH.C1Lorentz

theorem all_neutral {ι : Type*} [Fintype ι] (E q : ι → ℝ) (floor : ℝ)
    (positive : ∀ i, 0 ≤ E i) (charged : ∀ i, q i ≠ 0 → floor ≤ E i)
    (balanced : ∑ i, q i = 0) (below : ∑ i, E i < 2 * floor) :
    ∀ i, q i = 0 := by
  classical
  intro i
  by_contra hi
  have another : ∃ j, j ≠ i ∧ q j ≠ 0 := by
    by_contra! single
    have only : ∑ j, q j = q i :=
      Finset.sum_eq_single i (fun j _ h => single j h) (by simp)
    exact hi (only.symm.trans balanced)
  obtain ⟨j, hji, hj⟩ := another
  have pair : E i + E j ≤ ∑ x, E x := by
    calc
      E i + E j = ∑ x ∈ ({i, j} : Finset ι), E x := by simp [Ne.symm hji]
      _ ≤ ∑ x, E x := Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ _)
        (fun x _ _ => positive x)
  linarith [charged i hi, charged j hj]

/-- The observed invariant need only exclude the squared masses of allowed
*single* products. The catalogue may include modes with any internal labels. -/
theorem multiplicity (emissions : List Herm2) (catalogue : Set ℝ)
    (admitted : ∀ p, emissions = [p] → lorentzQ p ∈ catalogue)
    (released : 0 < emissions.sum.1)
    (excluded : lorentzQ emissions.sum ∉ catalogue) :
    2 ≤ emissions.length := by
  cases emissions with
  | nil => simp at released
  | cons p rest =>
    cases rest with
    | nil => simp at excluded; exact False.elim (excluded (admitted p rfl))
    | cons r tail => simp

/-- Distinct observed mass intervals can also bound the number of events
that could have had just one missing product, even with unknown masses. -/
theorem at_least_one_multiple {Event Mode : Type*} [Fintype Event] [Fintype Mode]
    (count : Event → ℕ) (interval : Event → Set ℝ) (massSq : Mode → ℝ)
    (released : ∀ i, 0 < count i)
    (single : ∀ i, count i = 1 → ∃ m, massSq m ∈ interval i)
    (disjoint : ∀ i j x, x ∈ interval i → x ∈ interval j → i = j)
    (more : Fintype.card Mode < Fintype.card Event) :
    ∃ i, 2 ≤ count i := by
  classical
  by_contra! h
  have one (i : Event) : count i = 1 := by have := h i; have := released i; omega
  choose mode hmode using fun i => single i (one i)
  have injects : Function.Injective mode := by
    intro i j eq
    apply disjoint i j (massSq (mode i)) (hmode i)
    rw [eq]
    exact hmode j
  exact (not_le_of_gt more) (Fintype.card_le_of_injective mode injects)

/-- In the total residual rest frame, all undetected photons together
have energy h and invariant square hsq. The energy bound is on their
*sum*. A nonzero lower bound on the remaining invariant survives
even with noncollinear undetected photons. -/
theorem subtract_radiation {M lo hi h b hsq restSq : ℝ} (ml : lo ≤ M)
    (mh : M ≤ hi) (b0 : 0 ≤ b) (small : 2*b < lo) (future : 0 ≤ h)
    (budget : h ≤ b) (photon_lower : 0 ≤ hsq) (photon_upper : hsq ≤ h^2)
    (ledger : restSq = M^2 - 2*M*h + hsq) :
    0 < lo^2 - 2*lo*b ∧ lo^2 - 2*lo*b ≤ restSq ∧ restSq ≤ hi^2 := by
  have nonnegM : 0 ≤ M := by linarith
  have nonnegLo : 0 < lo := by linarith
  have pos := mul_pos nonnegLo (sub_pos.mpr small)
  have mono := mul_nonneg (sub_nonneg.mpr ml) (show 0 ≤ M+lo-2*b by linarith)
  have used := mul_nonneg nonnegM (sub_nonneg.mpr budget)
  have cost := mul_nonneg future (show 0 ≤ 2*M-h by linarith)
  have upper := mul_nonneg (sub_nonneg.mpr mh) (show 0 ≤ hi+M by linarith)
  constructor
  · nlinarith
  constructor <;> nlinarith

end OPH.NeutralEjecta
