import Std

/-! A sharp comparison at a reciprocal seam converts a double and vacancy
into two single stocks. Its response to increasing one prepared stock by
one is supported at exactly one home throughout any common contact list.
The theorem concerns contrasts between two runs on the same enrollment. -/

namespace OPH.ReciprocalSeam

abbrev Load := Fin 3

def repair (x y : Load) : Load × Load :=
  if (x = 0 ∧ y = 2) ∨ (x = 2 ∧ y = 0) then (1, 1) else (x, y)

private def pairUnit (u v : Load × Load) : Prop :=
  (v.1.val = u.1.val + 1 ∧ v.2 = u.2) ∨
  (v.1 = u.1 ∧ v.2.val = u.2.val + 1)

private instance (u v : Load × Load) : Decidable (pairUnit u v) :=
  inferInstanceAs (Decidable ((_ ∧ _) ∨ (_ ∧ _)))

private theorem localLeft : ∀ x x' y : Load, x'.val = x.val + 1 →
    pairUnit (repair x y) (repair x' y) := by decide

private theorem localRight : ∀ x y y' : Load, y'.val = y.val + 1 →
    pairUnit (repair x y) (repair x y') := by decide

variable {α : Type} [DecidableEq α]

def UnitAt (p : α) (u v : α → Load) : Prop :=
  (v p).val = (u p).val + 1 ∧ ∀ k, k ≠ p → v k = u k

private def replacePair (a b : α) (w : Load × Load) (u : α → Load) (i : α) : Load :=
  if i = a then w.1 else if i = b then w.2 else u i

def service (a b : α) (u : α → Load) : α → Load :=
  replacePair a b (repair (u a) (u b)) u

private theorem liftPair {a b : α} (hab : a ≠ b) {u v : α → Load} {w z : Load × Load}
    (outside : ∀ k, k ≠ a → k ≠ b → v k = u k) (hz : pairUnit w z) :
    UnitAt a (replacePair a b w u) (replacePair a b z v) ∨
    UnitAt b (replacePair a b w u) (replacePair a b z v) := by
  rcases hz with ⟨hl, hr⟩ | ⟨hl, hr⟩
  · left
    refine ⟨by simpa [replacePair] using hl, ?_⟩
    intro k hka
    by_cases hkb : k = b
    · subst k
      simpa [replacePair, Ne.symm hab] using hr
    · simpa [replacePair, hka, hkb] using outside k hka hkb
  · right
    refine ⟨by simpa [replacePair, Ne.symm hab] using hr, ?_⟩
    intro k hkb
    by_cases hka : k = a
    · subst k
      simpa [replacePair] using hl
    · simpa [replacePair, hka, hkb] using outside k hka hkb

/-- An elementary response holds at its home or crosses the one serviced seam. -/
theorem service_unit {a b p : α} (hab : a ≠ b) {u v : α → Load} (h : UnitAt p u v) :
    ∃ q, UnitAt q (service a b u) (service a b v) ∧
      (q = p ∨ (p = a ∧ q = b) ∨ (p = b ∧ q = a)) := by
  by_cases hpa : p = a
  · subst p
    have H := liftPair hab (fun k hka _ => h.2 k hka)
      (w := repair (u a) (u b)) (z := repair (v a) (v b))
      (by rw [h.2 b (Ne.symm hab)]; exact localLeft _ _ _ h.1)
    rcases H with ha | hb
    · exact ⟨a, ha, Or.inl rfl⟩
    · exact ⟨b, hb, Or.inr (Or.inl ⟨rfl, rfl⟩)⟩
  by_cases hpb : p = b
  · subst p
    have H := liftPair hab (fun k _ hkb => h.2 k hkb)
      (w := repair (u a) (u b)) (z := repair (v a) (v b))
      (by rw [h.2 a hab]; exact localRight _ _ _ h.1)
    rcases H with ha | hb
    · exact ⟨a, ha, Or.inr (Or.inr ⟨rfl, rfl⟩)⟩
    · exact ⟨b, hb, Or.inl rfl⟩
  refine ⟨p, ⟨?_, ?_⟩, Or.inl rfl⟩
  · simpa [service, replacePair, hpa, hpb] using h.1
  · intro k hkp
    simp [service, replacePair, h.2 a (Ne.symm hpa), h.2 b (Ne.symm hpb), h.2 k hkp]

abbrev Contact (α : Type) := {e : α × α // e.1 ≠ e.2}

def sweep (bookings : List (Contact α)) (u : α → Load) : α → Load :=
  bookings.foldl (fun state e => service e.val.1 e.val.2 state) u

/-- On every finite common schedule exactly one final stock differs by one.
Applying the result to all prefixes gives the same statement at every event. -/
theorem sweep_unique_unit (bookings : List (Contact α)) {p : α} {u v : α → Load}
    (h : UnitAt p u v) : ∃ q, UnitAt q (sweep bookings u) (sweep bookings v) ∧
      ∀ r, UnitAt r (sweep bookings u) (sweep bookings v) → r = q := by
  have existence (s : List (Contact α)) (x y : α → Load) (i : α) (hi : UnitAt i x y) :
      ∃ j, UnitAt j (sweep s x) (sweep s y) := by
    induction s generalizing x y i with
    | nil => exact ⟨i, hi⟩
    | cons e tail ih =>
      obtain ⟨j, hj, _⟩ := service_unit e.property hi
      exact ih _ _ j hj
  obtain ⟨q, hq⟩ := existence bookings u v p h
  refine ⟨q, hq, ?_⟩
  intro r hr
  by_cases hne : r = q
  · exact hne
  have hd := hr.1
  have he := congrArg Fin.val (hq.2 r hne)
  omega

end OPH.ReciprocalSeam
