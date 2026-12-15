import Init

/-!
Scalar parts of the travelling and locality tests. The anticommuting
matrices, detector intervals and norm bounds are checked separately.
-/
namespace ReciprocalSeam.TurningScale
open Lean.Grind
variable {F : Type} [CommRing F]

/-- At three measured pitches one sum of squares predicts the travelling frequency. -/
theorem travel (a b c x y z : F)
    (hx : x^2 = a*(2-a)) (hy : y^2 = b*(2-b)) (hz : z^2 = c*(2-c)) :
    (a+b+c)^2+x^2+y^2+z^2 = 2*(a+b+c+a*b+a*c+b*c) := by
  rw [hx, hy, hz]
  grind

/-- An isolated cap reverses the signed coefficient and leaves the squared price. -/
theorem reverse (m d : F) : (-m)^2+d^2 = m^2+d^2 := by grind

/-- Summing the two opposite reports isolates the two matrix contributions
component by component. -/
theorem opposites (x y : F) : (x+y)^2+(x-y)^2 = 2*x^2+2*y^2 := by grind

/-- The nonnegative square on the right controls a missing comparison. -/
theorem recover (x y : F) : 2*(x+y)^2+2*x^2-y^2 = (2*x+y)^2 := by grind

/-- Each real component contributes a sum of squares to the variance estimate. -/
theorem spread (x y z : F) :
    2*((x-z)^2+(y-z)^2)-(x-y)^2 = (x+y-2*z)^2 := by grind

/-- A positive overlap with finite range cannot admit strict contraction
at every step. Apply to the nonzero projections of the bounded integer
orbit onto the proposed gap eigenspace. -/
theorem finiteOverlap {A : Type} (r : A → A → Prop)
    (irr : ∀ a, ¬r a a)
    (trans : ∀ a b c, r a b → r b c → r a c)
    (f : Nat → A) (s : List A) (covers : ∀ n, f n ∈ s)
    (shrinks : ∀ n, r (f (n+1)) (f n)) : False := by
  induction s generalizing f with
  | nil => simpa using covers 0
  | cons a rest ih =>
    by_cases hit : ∃ n, f n = a
    · obtain ⟨n, hn⟩ := hit
      have earlier (k : Nat) : r (f (n+1+k)) (f n) := by
        induction k with
        | zero => exact shrinks n
        | succ k hk => exact trans _ _ _ (shrinks _) hk
      apply ih (fun k => f (n+1+k))
      · intro k
        have h := covers (n+1+k)
        rcases List.mem_cons.mp h with eq | tail
        · have e := earlier k
          rw [eq, hn] at e
          exact (irr _ e).elim
        · exact tail
      · intro k
        exact shrinks _
    · apply ih f _ shrinks
      intro k
      rcases List.mem_cons.mp (covers k) with eq | tail
      · exact (hit ⟨k, eq⟩).elim
      · exact tail

end ReciprocalSeam.TurningScale
