import Mathlib.Tactic

namespace ReciprocalSeam.SharpFlight

/-- Two locally balanced sharp output pairs, whose totals differ by one,
differ by one on exactly one end. Either resolution of an odd total is allowed. -/
theorem balanced_unit {a b c d : ℕ}
    (h₁ : a ≤ b + 1) (h₂ : b ≤ a + 1)
    (h₃ : c ≤ d + 1) (h₄ : d ≤ c + 1) (sum : c + d = a + b + 1) :
    (c = a + 1 ∧ d = b) ∨ (c = a ∧ d = b + 1) := by omega

variable {Site : Type*} [DecidableEq Site]

def serve (a b : Site) (rule : ℕ → ℕ → ℕ × ℕ) (u : Site → ℕ) (i : Site) : ℕ :=
  if i = a then (rule (u a) (u b)).1 else if i = b then (rule (u a) (u b)).2 else u i

def OneUp (u v : Site → ℕ) : Prop :=
  ∃ k, v k = u k + 1 ∧ ∀ j, j ≠ k → v j = u j

/-- Any deterministic conservative balancing rule preserves a single signed
difference between copies. A fixed common rule also couples unaffected contacts. -/
theorem one_service (a b : Site) (hab : a ≠ b) (rule : ℕ → ℕ → ℕ × ℕ)
    (u v : Site → ℕ)
    (law : ∀ s ∈ [u, v], let p := rule (s a) (s b)
      p.1 + p.2 = s a + s b ∧ p.1 ≤ p.2 + 1 ∧ p.2 ≤ p.1 + 1)
    (one : OneUp u v) :
    OneUp (serve a b rule u) (serve a b rule v) := by
  obtain ⟨k, add, same⟩ := one
  by_cases hit : k = a ∨ k = b
  · have total : v a + v b = u a + u b + 1 := by
      rcases hit with h | h
      · subst k; rw [add, same b hab.symm]; omega
      · subst k; rw [add, same a hab]; omega
    obtain ⟨sum₁, hu₁, hu₂⟩ := law u (by simp)
    obtain ⟨sum₂, hv₁, hv₂⟩ := law v (by simp)
    have outside (j : Site) (ja : j ≠ a) (jb : j ≠ b) : v j = u j := by
      apply same
      rcases hit with ha | hb <;> grind
    rcases balanced_unit hu₁ hu₂ hv₁ hv₂ (by omega) with h | h
    · refine ⟨a, by simp [serve, h.1], fun j ja => ?_⟩
      by_cases jb : j = b
      · simp [serve, jb, hab.symm, h.2]
      · simp [serve, ja, jb, outside j ja jb]
    · refine ⟨b, by simp [serve, hab.symm, h.2], fun j jb => ?_⟩
      by_cases ja : j = a
      · simp [serve, ja, h.1]
      · simp [serve, ja, jb, outside j ja jb]
  · have ka : k ≠ a := fun h => hit (Or.inl h)
    have kb : k ≠ b := fun h => hit (Or.inr h)
    refine ⟨k, by simp [serve, ka, kb, add], fun j jk => ?_⟩
    simp [serve, same a ka.symm, same b kb.symm, same j jk]

omit [DecidableEq Site] in
theorem common_history (steps : List ((Site → ℕ) → (Site → ℕ)))
    (keeps : ∀ f ∈ steps, ∀ u v, OneUp u v → OneUp (f u) (f v))
    (u v : Site → ℕ) (one : OneUp u v) :
    OneUp (steps.foldl (fun s f => f s) u) (steps.foldl (fun s f => f s) v) := by
  induction steps generalizing u v with
  | nil => exact one
  | cons f rest ih =>
    exact ih (fun g hg => keeps g (List.mem_cons_of_mem _ hg)) _ _
      (keeps f List.mem_cons_self u v one)

/-- The sharp part of the registered v3 primary service. -/
def repair (x y : ℕ) : ℕ × ℕ :=
  if (x = 0 ∧ y = 2) ∨ (x = 2 ∧ y = 0) then (1, 1) else (x, y)

theorem native_balances (x y : ℕ) (hx : x ≤ 2) (hy : y ≤ 2) :
    let p := repair x y
    p.1 + p.2 = x + y ∧ p.1 ≤ p.2 + 1 ∧ p.2 ≤ p.1 + 1 := by
  unfold repair; split <;> simp_all <;> omega

/-- On either extreme background, the opposite extreme can only disappear,
and a new deviation from the background requires that opposite at the peer. -/
theorem extreme_step (bg opp x y : ℕ) (extremes : (bg, opp) = (0, 2) ∨ (bg, opp) = (2, 0)) :
    ((repair x y).1 = opp → x = opp) ∧
    ((repair x y).2 = opp → y = opp) ∧
    ((repair x y).1 ≠ bg → x ≠ bg ∨ y = opp) ∧
    ((repair x y).2 ≠ bg → y ≠ bg ∨ x = opp) := by
  rcases extremes with h | h <;> simp only [Prod.mk.injEq] at h <;>
    rcases h with ⟨rfl, rfl⟩ <;> unfold repair <;> split <;> simp_all <;> omega

/-- Home is the original disturbance and Near contains Home and its neighbours.
Opposite extreme loads stay in Home, so a newly disturbed neighbour is in Near. -/
def Confined (home near : Site → Prop) (bg opp : ℕ) (u : Site → ℕ) : Prop :=
  (∀ i, u i = opp → home i) ∧ (∀ i, u i ≠ bg → near i)

theorem confined_service (a b : Site) (home near : Site → Prop) (bg opp : ℕ)
    (extremes : (bg, opp) = (0, 2) ∨ (bg, opp) = (2, 0))
    (ab : home a → near b) (ba : home b → near a)
    (u : Site → ℕ) (h : Confined home near bg opp u) :
    Confined home near bg opp (serve a b repair u) := by
  obtain ⟨xa, yb, receiveA, receiveB⟩ := extreme_step _ _ (u a) (u b) extremes
  obtain ⟨stay, shell⟩ := h
  constructor
  · intro i hi
    by_cases ia : i = a
    · subst i; exact stay a (xa (by simpa [serve] using hi))
    by_cases ib : i = b
    · subst i; exact stay b (yb (by simpa [serve, ia] using hi))
    exact stay i (by simpa [serve, ia, ib] using hi)
  · intro i hi
    by_cases ia : i = a
    · subst i
      exact (receiveA (by simpa [serve] using hi)).elim (shell a) (fun t => ba (stay b t))
    by_cases ib : i = b
    · subst i
      exact (receiveB (by simpa [serve, ia] using hi)).elim (shell b) (fun t => ab (stay a t))
    exact shell i (by simpa [serve, ia, ib] using hi)

/-- A single background stock is restored through any primary contact. -/
theorem single_background (x : ℕ) : (repair 1 x).1 = 1 ∧ (repair x 1).2 = 1 := by
  simp [repair]

end ReciprocalSeam.SharpFlight
