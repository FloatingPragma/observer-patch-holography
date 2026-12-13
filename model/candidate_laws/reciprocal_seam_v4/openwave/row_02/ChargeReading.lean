import Init

/-!
One transported label on a single-charge path, and the remaining phase
freedom in a two-stop measurement. The reduction of a recorded sweep to
the flag below, and the extraction of the two row gauges from calibrated
interference, are separate hypotheses checked in TOMOGRAPHY.md.
-/

namespace ReciprocalSeam.ChargeReading

/-- Finite linear combinations of positions up through j. -/
inductive Through {V F : Type} (add : V → V → V) (scale : F → V → V)
    (e : Nat → V) (j : Nat) : V → Prop where
  | basis (i : Nat) (hi : i ≤ j) : Through add scale e j (e i)
  | plus {x y : V} : Through add scale e j x → Through add scale e j y →
      Through add scale e j (add x y)
  | times (a : F) {x : V} : Through add scale e j x →
      Through add scale e j (scale a x)

/-- If two linear maps agree on the endpoint and intertwine the sweep,
    they agree throughout a path with a transmitting upper Hessenberg
    sweep. Apply this to a conserved tag and its endpoint scalar. -/
theorem one_label {V F : Type} (add : V → V → V) (scale : F → V → V)
    (e : Nat → V) (U A B : V → V) (N : Nat)
    (aAdd : ∀ x y, A (add x y) = add (A x) (A y))
    (bAdd : ∀ x y, B (add x y) = add (B x) (B y))
    (aMul : ∀ c x, A (scale c x) = scale c (A x))
    (bMul : ∀ c x, B (scale c x) = scale c (B x))
    (aU : ∀ x, A (U x) = U (A x)) (bU : ∀ x, B (U x) = U (B x))
    (first : A (e 0) = B (e 0))
    (step : ∀ j, j + 1 < N → ∃ c v,
      Through add scale e j v ∧ e (j+1) = add (scale c (U (e j))) v)
    (k : Nat) (hk : k < N) : A (e k) = B (e k) := by
  induction k using Nat.strongRecOn with
  | ind k ih =>
    cases k with
    | zero => exact first
    | succ j =>
      obtain ⟨c, v, hv, eq⟩ := step j hk
      have agree : A v = B v := by
        clear eq
        induction hv with
        | basis i hi => exact ih i (by omega) (by omega)
        | plus _ _ hx hy => rw [aAdd, bAdd, hx, hy]
        | times a _ hx => rw [aMul, bMul, hx]
      have prev := ih j (by omega) (by omega)
      rw [eq, aAdd, bAdd, aMul, bMul, aU, bU, agree, prev]

/-- After taking the product of the second and adjoint first sweep, the
    two gauges satisfy d_i d_j V_ij = c_i V_ij. The diagonal and one
    transmitting neighbour at every step leave only a common phase. -/
theorem one_phase {F : Type} [Mul F] [OfNat F 0] (cancelRight : ∀ a b x : F,
    x ≠ 0 → a*x = b*x → a = b)
    (cancelLeft : ∀ a b x : F, x ≠ 0 → x*a = x*b → a = b)
    (d c : Nat → F) (V : Nat → Nat → F) (N : Nat)
    (nz : ∀ i, i < N → d i ≠ 0)
    (diag : ∀ i, i < N → V i i ≠ 0)
    (edge : ∀ i, i+1 < N → V i (i+1) ≠ 0)
    (matchRows : ∀ i j, i < N → j < N → (d i * d j) * V i j = c i * V i j)
    (k : Nat) (hk : k < N) : d k = d 0 := by
  induction k with
  | zero => rfl
  | succ i ih =>
    have hi : i < N := by omega
    have stay := cancelRight _ _ _ (diag i hi) (matchRows i i hi hi)
    have move := cancelRight _ _ _ (edge i hk) (matchRows i (i+1) hi hk)
    exact (cancelLeft _ _ _ (nz i hi) (move.trans stay.symm)).trans (ih hi)

end ReciprocalSeam.ChargeReading
