import Std

namespace ReciprocalSeam.JointTurns

/-- Coefficients can be complex. Only their equality and a distinguished
zero are needed. This is the entrywise equation T Eᵢⱼ = Eᵢⱼ T for every
available matrix unit on the active index and arbitrary spectator indices. -/
def Commutes {α ι σ : Type} [DecidableEq ι] (z : α)
    (T : ι → σ → ι → σ → α) : Prop :=
  ∀ i j a b s t, (if b = j then T a s i t else z) =
                  (if a = i then T j s b t else z)

/-- All remaining operators act on the repeated copies alone. -/
theorem remaining {α ι σ : Type} [DecidableEq ι] (z : α) (ref : ι)
    (T : ι → σ → ι → σ → α) (h : Commutes z T) (a b : ι) (s t : σ) :
    T a s b t = if a = b then T ref s ref t else z := by
  simpa using h b ref a ref s t

/-- With just one copy there is only a scalar. -/
theorem oneCopy {α ι : Type} [DecidableEq ι] (z : α) (ref : ι)
    (T : ι → Unit → ι → Unit → α) (h : Commutes z T) :
    ∃ c, ∀ a b, T a () b () = if a = b then c else z := by
  exact ⟨T ref () ref (), fun a b => remaining z ref T h a b () ()⟩

/-- A protocol may choose the next generator from any prior transcript.
At a fixed leaf, if each labelled operation preserves the common projection,
every finite composition has the same visible action. -/
theorem allWords {G A B : Type} (forget : A → B)
    (step : A → G → A) (seen : B → G → B)
    (single : ∀ x g, forget (step x g) = seen (forget x) g)
    (x : A) (word : List G) :
    forget (word.foldl step x) = word.foldl seen (forget x) := by
  induction word generalizing x with
  | nil => rfl
  | cons g gs ih =>
    simp only [List.foldl_cons, ih, single]

/-- Relative amplitudes of all steps, outcome weights included, agree then
on every sequence of the same experimental settings. -/
theorem repeatedCopy {G A B R : Type} (forget : A → B)
    (step : A → G → A) (seen : B → G → B) (readout : B → R)
    (single : ∀ x g, forget (step x g) = seen (forget x) g)
    (x y : A) (start : forget x = forget y) (word : List G) :
    readout (forget (word.foldl step x)) = readout (forget (word.foldl step y)) := by
  rw [allWords forget step seen single, allWords forget step seen single, start]

end ReciprocalSeam.JointTurns
