import Mathlib.Data.Finset.Card
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

/-! Two collision counts and the rate comparison. Detector calibration,
load preparation, geometry and the conditional horizon map are inputs. -/

namespace ReciprocalSeam.CountedPool
open Finset

/-- Each competing centre loses at least one leaf. A leaf has just one
opposite neighbour, so its centre can be recovered. -/
theorem competing {α : Type*} [DecidableEq α] (used eligible centres : Finset α)
    (leaf owner : α → α) (inc : used ⊆ eligible)
    (miss : ∀ v ∈ centres, leaf v ∈ eligible ∧ leaf v ∉ used)
    (sole : ∀ v ∈ centres, owner (leaf v) = v) :
    used.card + centres.card ≤ eligible.card := by
  have inj : Set.InjOn leaf (↑centres : Set α) := by
    intro x hx y hy e
    exact (sole x hx).symm.trans ((congrArg owner e).trans (sole y hy))
  have sub : centres.image leaf ⊆ eligible \ used := by
    intro a ha
    obtain ⟨v, hv, rfl⟩ := mem_image.mp ha
    exact mem_sdiff.mpr (miss v hv)
  have h := card_le_card sub
  rw [card_image_of_injOn inj, card_sdiff_of_subset inc] at h
  have := card_le_card inc
  omega

/-- For a noiseless exposure label with reference weight w, the new
conditional factor is multiplied by 1/w. B is the sum of the factors. -/
theorem label_factor {a b w B : ℝ} (nonneg : 0 ≤ a) (moment : a ≤ b)
    (weight : w*B = b^4) : a^4 ≤ w*B := by
  rw [weight]
  exact pow_le_pow_left₀ nonneg moment 4

/-- Upper bounds on ln 2, ln 4.16 and ln 5.54 used here are certified
separately. All counts are divided by the number of owners. -/
theorem counted_rate {k g f overhead rate : ℝ} (births : k ≤ 0.051421)
    (grants : g ≤ 1/4) (formed : f ≤ k) (finite : overhead ≤ 0.000001)
    (read : rate ≤ k*0.69315 + (g-f)*1.42552 + f*1.712 + overhead) :
    rate < 0.40676 ∧ rate < 0.40774206035 := by
  constructor <;> linarith

/-- Only for an observer identifying the pooled message rate itself with
the calibrated vacuum entropy density. See QuantumWindow.rate_product. -/
theorem conditional_rate {sigma H : ℝ} (positive : 0 ≤ H)
    (geometric : 1245.443 < H^2*sigma)
    (cap : sigma ≤ 0.406340) : 55.36 < H := by
  by_contra! h
  have upper := pow_le_pow_left₀ positive h 2
  have lower := mul_le_mul_of_nonneg_left cap (sq_nonneg H)
  linarith only [geometric, upper, lower]

end ReciprocalSeam.CountedPool
