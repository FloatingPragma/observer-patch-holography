import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace ReciprocalSeam.Compression

/-- Change of the pointer mean when agreement goes from one half to three quarters. -/
noncomputable def change (vac left right both : ℝ) : ℝ :=
  (3*vac + left + right + 3*both)/8 - (vac + left + right + both)/4

/-- Each pair of product reference signs has weight 1/4 in the mixed input.
The two single-stock and the vacant readings need their own controls. -/
theorem ordinary_reference_prediction (vac left right both uu ud du dd : ℝ)
    (reference : both = (uu + ud + du + dd)/4) :
    change vac left right both =
      (4*vac - 4*left - 4*right + uu + ud + du + dd)/32 := by
  rw [reference]
  unfold change
  ring

/-- Four bounded errors on the word means propagate through this signed contrast.
The bounds need not be independent. -/
theorem contrast_error (a b c d e f g h ea eb ec ed : ℝ)
    (ha : |a - e| ≤ ea) (hb : |b - f| ≤ eb)
    (hc : |c - g| ≤ ec) (hd : |d - h| ≤ ed) :
    |change a b c d - change e f g h| ≤ (ea + eb + ec + ed)/8 := by
  rcases abs_le.mp ha with ⟨ha₀,ha₁⟩
  rcases abs_le.mp hb with ⟨hb₀,hb₁⟩
  rcases abs_le.mp hc with ⟨hc₀,hc₁⟩
  rcases abs_le.mp hd with ⟨hd₀,hd₁⟩
  unfold change
  apply abs_le.mpr
  constructor <;> linarith

/-- The reference single- and two-stock singlet loads leave the triplet's
compression coefficient free. The word 11 triplet probability is 3/4. -/
theorem triplet_response (tripletGap : ℝ) :
    change 0 1 1 ((1/4)*2 + (3/4)*(2 + tripletGap)) = 3*tripletGap/32 := by
  unfold change
  ring

end ReciprocalSeam.Compression
