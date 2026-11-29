import Mathlib.Tactic

namespace OPH.MamenasVisser.RealRelay

noncomputable section

open scoped ComplexConjugate

variable {ι : Type*} [Fintype ι]

def mirror (v : ι → ℂ) : ι → ℂ := fun j => conj (v j)

def cross (u v : ι → ℂ) : ℝ :=
  Complex.normSq (∑ j, conj (u j) * v j)

theorem cross_both (u v : ι → ℂ) :
    cross (mirror u) (mirror v) = cross u v := by
  have h : (∑ j, conj (mirror u j) * mirror v j) =
      conj (∑ j, conj (u j) * v j) := by simp [mirror]
  unfold cross
  rw [h, Complex.normSq_conj]

def useMirror (b : Bool) (v : ι → ℂ) : ι → ℂ := if b then mirror v else v

/-- Across the boundary of the conjugated sites each contact has a real
endpoint. Its full pure-stock SWAP sign distribution is unchanged. -/
theorem cross_collar (a b : Bool) (u v : ι → ℂ)
    (collar : a ≠ b → mirror u = u ∨ mirror v = v) :
    cross (useMirror a u) (useMirror b v) = cross u v := by
  cases a <;> cases b
  · rfl
  · rcases collar (by decide) with hu | hv
    · simpa [useMirror, hu] using cross_both u v
    · simp [useMirror, hv]
  · rcases collar (by decide) with hu | hv
    · simp [useMirror, hu]
    · simpa [useMirror, hv] using cross_both u v
  · exact cross_both u v

def service (r : ι → ι → ℝ) (v : ι → ℂ) : ι → ℂ :=
  fun i => ∑ j, (r i j : ℂ) * v j

/-- Every local real turn commutes with the source intervention. -/
theorem local_service (r : ι → ι → ℝ) (v : ι → ℂ) :
    mirror (service r v) = service r (mirror v) := by
  funext i
  simp [mirror, service]

theorem real_stays_real (r : ι → ι → ℝ) (v : ι → ℂ) (h : mirror v = v) :
    mirror (service r v) = service r v := by rw [local_service, h]

def wordRead {S E : Type*} (prob : S → E → ℝ) (step : S → E → S)
    (read : S → ℝ) (s : S) : List E → ℝ
  | [] => read s
  | e :: tail => prob s e * wordRead prob step read (step s e) tail

/-- Equal booking probabilities and preservation of the relation at each
service imply equal joint probabilities of an entire public history and
any final outcome whose read agrees on related preparations. -/
theorem finite_history {S E : Type*} (rel : S → S → Prop)
    (prob : S → E → ℝ) (step : S → E → S) (read : S → ℝ)
    (hp : ∀ {a b}, rel a b → ∀ e, prob a e = prob b e)
    (hs : ∀ {a b}, rel a b → ∀ e, rel (step a e) (step b e))
    (hr : ∀ {a b}, rel a b → read a = read b)
    (word : List E) {a b} (hab : rel a b) :
    wordRead prob step read a word = wordRead prob step read b word := by
  induction word generalizing a b with
  | nil => exact hr hab
  | cons e tail ih => simp only [wordRead, hp hab e, ih (hs hab e)]

end

end OPH.MamenasVisser.RealRelay
