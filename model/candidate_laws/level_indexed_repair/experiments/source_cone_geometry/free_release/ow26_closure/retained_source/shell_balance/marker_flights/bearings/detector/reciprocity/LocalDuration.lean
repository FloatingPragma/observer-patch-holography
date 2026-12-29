import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace OPH.ReciprocalFlight

structure Passage where
  first : ℝ
  last : ℝ

def Inside (a b : Passage) : Prop := b.first < a.first ∧ a.last < b.last

/-- The inputs are the respective complete local records through the second receipt.
    The two duration functions may differ and need not be linear or monotone. -/
theorem no_local_duration {Book₀ Book₁ : Type*} {a a' : Book₀} {b b' : Book₁}
    {u v u' v' : Passage} (same₀ : a = a') (same₁ : b = b')
    (first : Inside u v) (second : Inside v' u') :
    ¬ ∃ (d₀ : Book₀ → ℝ) (d₁ : Book₁ → ℝ),
      d₀ a = u.last - u.first ∧ d₁ b = v.last - v.first ∧
      d₀ a' = u'.last - u'.first ∧ d₁ b' = v'.last - v'.first := by
  rintro ⟨d₀, d₁, h₀, h₁, h₀', h₁'⟩
  subst a'
  subst b'
  obtain ⟨fl, fr⟩ := first
  obtain ⟨sl, sr⟩ := second
  linarith only [fl, fr, sl, sr, h₀, h₁, h₀', h₁']

assert_no_sorry no_local_duration

end OPH.ReciprocalFlight
