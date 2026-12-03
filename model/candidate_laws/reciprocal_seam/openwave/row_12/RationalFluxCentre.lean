import Mathlib.Algebra.Field.Rat
import Mathlib.Data.ZMod.Basic

/-! The electric face update acts on rational flux readings, in units of `e/3`.
This obstructs a direct, locally additive decoder into the order-three colour
centre. It leaves open a separate colour-link register or a decoder with a
different domain or composition rule. -/

namespace ReciprocalSeam.RationalFluxCentre

theorem additive_decoder_zero (decode : ℚ →+ ZMod 3) (flux : ℚ) :
    decode flux = 0 := by
  have three_thirds : (3 : ℕ) • (flux / 3) = flux := by
    rw [nsmul_eq_mul, Nat.cast_ofNat, mul_comm, div_mul_cancel₀ _ (by decide : (3 : ℚ) ≠ 0)]
  have three_zero : (3 : ZMod 3) = 0 := by decide
  calc
    decode flux = decode ((3 : ℕ) • (flux / 3)) := by rw [three_thirds]
    _ = (3 : ℕ) • decode (flux / 3) := map_nsmul decode _ _
    _ = 0 := by simp [nsmul_eq_mul, three_zero]

/-- The measured face step splits one flux unit into `8/9` and `1/9`.
If a decoder composes the first reading from eight ninths and adds the two
path readings, its total colour-centre reading has to vanish. -/
theorem face_split_decodes_to_zero (oneNinth eightNinths total : ZMod 3)
    (eightEqual : eightNinths = (8 : ℕ) • oneNinth)
    (pathAddition : total = eightNinths + oneNinth) : total = 0 := by
  have nine_zero : (9 : ZMod 3) = 0 := by decide
  calc
    total = (8 : ℕ) • oneNinth + oneNinth := by rw [pathAddition, eightEqual]
    _ = (9 : ℕ) • oneNinth := (succ_nsmul oneNinth 8).symm
    _ = 0 := by simp [nsmul_eq_mul, nine_zero]

end ReciprocalSeam.RationalFluxCentre
