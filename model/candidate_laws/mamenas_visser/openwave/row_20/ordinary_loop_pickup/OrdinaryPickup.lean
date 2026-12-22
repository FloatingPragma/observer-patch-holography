import Mathlib

namespace OrdinaryLoopPickup

/-- Compare the recorded material change to the separately recorded work supply. -/
def netGain (entry exit startReserve finishReserve : ℤ) : ℤ :=
  exit - entry - (startReserve - finishReserve)

/-- Every supported ordinary receiver word satisfies the local work balance. -/
theorem gain_of_balanced_record (entry exit startReserve finishReserve : ℤ)
    (balance : exit + finishReserve = entry + startReserve) :
    netGain entry exit startReserve finishReserve = 0 := by
  unfold netGain
  omega

variable {Count : Type*} [Fintype Count]

/-- The distribution of one local meter event is fixed by the law of the posted
count and the measured local conditional probability for every count. -/
theorem meter_after_posted_count
    (ordinary recorded conditional : Count → ℚ)
    (sameCountLaw : ∀ n, ordinary n = recorded n) :
    (∑ n, ordinary n * conditional n) = ∑ n, recorded n * conditional n := by
  exact Finset.sum_congr rfl (by intro n _; rw [sameCountLaw n])

/-- Conditioning can distinguish two source keys only through a count to which
the local effect responds. A constant local effect has one law for every key. -/
theorem insensitive_receiver (left right conditional : Count → ℚ) (p : ℚ)
    (leftMass : (∑ n, left n) = 1) (rightMass : (∑ n, right n) = 1)
    (constant : ∀ n, conditional n = p) :
    (∑ n, left n * conditional n) = ∑ n, right n * conditional n := by
  simp only [constant, ← Finset.sum_mul, leftMass, rightMass]

/-- A later local comparison preserves equality between histories whenever its
own component's input agrees. Induction applies to every finite schedule for
which the checked exterior crossings have no effect on the component. -/
theorem unchanged_component {A B : Type*} (localRecord : A → B)
    (steps : List (A → A))
    (localStep : ∀ step ∈ steps, ∀ x y, localRecord x = localRecord y →
      localRecord (step x) = localRecord (step y))
    (x y : A) (startEqual : localRecord x = localRecord y) :
    localRecord (steps.foldl (fun input step => step input) x) =
      localRecord (steps.foldl (fun input step => step input) y) := by
  induction steps generalizing x y with
  | nil => exact startEqual
  | cons step rest ih =>
      apply ih
      · intro next inside
        exact localStep next (List.mem_cons_of_mem _ inside)
      · exact localStep step (by simp) x y startEqual

end OrdinaryLoopPickup
