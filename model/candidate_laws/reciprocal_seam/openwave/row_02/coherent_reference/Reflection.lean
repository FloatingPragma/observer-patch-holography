import Std

/-! Integer thirds of e. The regional test requires all site words on one fixed
aperture. It does not exclude a symmetry of a restricted preparation. -/

namespace ReciprocalSeam.Row02.Reflection

def Allowed (q : Int) : Prop := q = -3 ∨ q = 0 ∨ q = 1

def Attainable (n : Nat) (q : Int) : Prop :=
  ∃ xs : List Int, xs.length = n ∧ (∀ x ∈ xs, Allowed x) ∧ xs.sum = q

/-- The first step above the minimum costs at least three thirds. -/
theorem bounds {n : Nat} {q : Int} (h : Attainable n q) :
    -3 * (n : Int) ≤ q ∧ q ≤ n ∧ q ≠ -3 * (n : Int) + 1 := by
  obtain ⟨xs, rfl, ok, rfl⟩ := h
  induction xs with
  | nil => decide
  | cons x xs ih =>
    have hx : Allowed x := ok x (by simp)
    have tail := ih (fun y hy => ok y (by simp [hy]))
    unfold Allowed at hx
    simp only [List.length_cons, List.sum_cons]
    omega

theorem prepend {n : Nat} {q x : Int} (hx : Allowed x) (h : Attainable n q) :
    Attainable (n + 1) (x + q) := by
  obtain ⟨xs, rfl, ok, rfl⟩ := h
  exact ⟨x :: xs, rfl, by simpa [hx] using ok, rfl⟩

theorem extremes (n : Nat) :
    Attainable n (-3 * (n : Int)) ∧ Attainable n n := by
  induction n with
  | zero => exact ⟨⟨[], rfl, by simp, rfl⟩, ⟨[], rfl, by simp, rfl⟩⟩
  | succ n ih =>
    rw [show -3 * ((n + 1 : Nat) : Int) = -3 + -3 * (n : Int) by omega,
        show ((n + 1 : Nat) : Int) = 1 + (n : Int) by omega]
    exact ⟨prepend (Or.inl rfl) ih.1, prepend (Or.inr (Or.inr rfl)) ih.2⟩

/-- Reflection of the extrema forces the image of n−1 to lie in the gap. -/
theorem no_reflection (n : Nat) (hn : 0 < n) (c : Int) :
    ¬ (∀ q, Attainable n q → Attainable n (c - q)) := by
  have near : Attainable n ((n : Int) - 1) := by
    cases n with
    | zero => omega
    | succ m =>
      rw [show ((m + 1 : Nat) : Int) - 1 = 0 + (m : Int) by omega]
      exact prepend (Or.inr (Or.inl rfl)) (extremes m).2
  intro reflect
  have a := bounds (reflect _ (extremes n).1)
  have b := bounds (reflect _ (extremes n).2)
  have d := bounds (reflect _ near)
  omega

/-- An upper starts at zero. If the change of the incident cut equals
the change of charge, it cannot reverse the lower-to-colour change of +4. -/
theorem upper_cut {q delta : Int} (hq : Allowed q) (cut : delta = q - 0) :
    -3 ≤ delta ∧ delta ≠ -(1 - (-3)) := by
  unfold Allowed at hq
  omega

end ReciprocalSeam.Row02.Reflection
