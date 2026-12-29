import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Data.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic

namespace OPH.CommonFlight

/-- Every function of any fixed local record agrees on the measured equal pairs. -/
theorem masked_differences {Z : Type*} (f : Z → ℝ) (obsEven obsOdd : Fin 8 → Z)
    (equal : ∀ i, obsEven i = obsOdd i) :
    ∑ i, (f (obsOdd i) - f (obsEven i)) = 0 := by simp [equal]

/-- The two witnessed double circuits each give P ≤ 3 cT/2. In units of
eta times area, each odd-minus-even difference is at most K sqrt(3)/16.
The other six source pairs must carry the remaining required contrast. -/
theorem another_pair (g₁ g₂ : ℝ) (g : Fin 6 → ℝ) (K : ℝ)
    (balance : g₁+g₂+∑ i, g i = 4*Real.log 3)
    (cap₁ : g₁ ≤ K*Real.sqrt 3/16) (cap₂ : g₂ ≤ K*Real.sqrt 3/16) :
    ∃ i, (4*Real.log 3-K*Real.sqrt 3/8)/6 ≤ g i := by
  by_contra! h
  have hs := Finset.sum_lt_sum_of_nonempty
    (s := (Finset.univ : Finset (Fin 6))) Finset.univ_nonempty (fun i _ => h i)
  simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul,
    Nat.cast_ofNat] at hs
  linarith

/-- Supplying the relay bit on the two double circuits leaves all other
differences zero for a reader restricted to this enrolled protocol. -/
theorem relay_floor (g₁ g₂ K : ℝ) (balance : g₁+g₂=4*Real.log 3)
    (cap₁ : g₁ ≤ K*Real.sqrt 3/16) (cap₂ : g₂ ≤ K*Real.sqrt 3/16) :
    32*Real.log 3/Real.sqrt 3 ≤ K := by
  apply (div_le_iff₀ (Real.sqrt_pos.2 (by norm_num : (0:ℝ)<3))).2
  linarith

end OPH.CommonFlight
