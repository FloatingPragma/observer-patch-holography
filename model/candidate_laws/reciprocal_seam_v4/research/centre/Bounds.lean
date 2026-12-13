import Mathlib.Data.Finset.Card
import Mathlib.Util.AssertNoSorry

/-! The selected edges are the contacts whose central reading is odd.
Incidences count edges once at each end. Vacancies, colours and doubles
are even. Only the two weak singles u and v give odd vertex sums.
The budget here concerns weak parity and credit on weak singles alone. -/

namespace ReciprocalSeamV4.Centre

variable {E V : Type*} [DecidableEq V]

/-- Use a distinct edge identifier even if two contacts share endpoints. -/
def incident (ends : E → V × V) (s : Finset E) (x : V) : Finset E :=
  s.filter fun e => x = (ends e).1 ∨ x = (ends e).2

def joins (ends : E → V × V) (e : E) (x y : V) : Prop :=
  (ends e = (x, y) ∨ ends e = (y, x))

/-- For a single charged opening the active contacts themselves are
a path. One unspent unit gives a single edge. Zero gives two edges
through a third vertex. No assumption about other paths is needed. -/
theorem weak_path (ends : E → V × V) (s : Finset E) (u v : V) (credit : ℕ)
    (distinct : u ≠ v) (proper : ∀ e ∈ s, (ends e).1 ≠ (ends e).2)
    (boundary : ∀ x, (incident ends s x).card % 2 = 1 ↔ x = u ∨ x = v)
    (budget : s.card + credit = 2) :
    (s.card = 1 ∧ credit = 1 ∧ ∃ e ∈ s, joins ends e u v) ∨
    (s.card = 2 ∧ credit = 0 ∧ ∃ w, w ≠ u ∧ w ≠ v ∧
      ∃ e ∈ s, ∃ f ∈ s, e ≠ f ∧ joins ends e u w ∧ joins ends f w v) := by
  have sub (x : V) : incident ends s x ⊆ s := Finset.filter_subset _ _
  have endpoint (x : V) (hx : x = u ∨ x = v) :
      (incident ends s x).card = 1 := by
    have h := (boundary x).mpr hx
    have le := Finset.card_le_card (sub x)
    omega
  have middle (x : V) (hu : x ≠ u) (hv : x ≠ v)
      (hit : (incident ends s x).Nonempty) :
      incident ends s x = s ∧ s.card = 2 := by
    have pos := Finset.card_pos.mpr hit
    have even : (incident ends s x).card % 2 ≠ 1 := by
      rw [Ne, boundary]
      exact not_or.mpr ⟨hu, hv⟩
    have le := Finset.card_le_card (sub x)
    exact ⟨Finset.eq_of_subset_of_card_le (sub x) (by omega), by omega⟩
  obtain ⟨e, he⟩ := Finset.card_pos.mp (by rw [endpoint u (.inl rfl)]; decide :
    0 < (incident ends s u).card)
  have es := sub u he
  obtain ⟨w, wu, ew⟩ : ∃ w, w ≠ u ∧ joins ends e u w := by
    have ne := proper e es
    rcases (Finset.mem_filter.mp he).2 with h | h
    · exact ⟨(ends e).2, by rw [h]; exact Ne.symm ne, .inl (by rw [h])⟩
    · exact ⟨(ends e).1, by rw [h]; exact ne, .inr (by rw [h])⟩
  by_cases wv : w = v
  · subst w
    have ev : e ∈ incident ends s v := by
      refine Finset.mem_filter.mpr ⟨es, ?_⟩
      rcases ew with h | h <;> simp [h]
    have one : s.card ≤ 1 := by
      have only (f : E) (fs : f ∈ s) : f = e := by
        let x := (ends f).1
        have fx : f ∈ incident ends s x := Finset.mem_filter.mpr ⟨fs, .inl rfl⟩
        by_cases xu : x = u
        · rw [xu] at fx
          exact Finset.card_le_one.mp (endpoint u (.inl rfl)).le _ fx _ he
        by_cases xv : x = v
        · rw [xv] at fx
          exact Finset.card_le_one.mp (endpoint v (.inr rfl)).le _ fx _ ev
        have ex : e ∈ incident ends s x := by
          rw [(middle x xu xv ⟨f, fx⟩).1]
          exact es
        have h := (Finset.mem_filter.mp ex).2
        rcases ew with h' | h' <;> simp [h', xu, xv] at h
      exact Finset.card_le_one.mpr fun a ha b hb => (only a ha).trans (only b hb).symm
    have pos := Finset.card_pos.mpr (show s.Nonempty from ⟨e, es⟩)
    exact .inl ⟨by omega, by omega, e, es, ew⟩
  · have hit : e ∈ incident ends s w := by
      refine Finset.mem_filter.mpr ⟨es, ?_⟩
      rcases ew with h | h <;> simp [h]
    obtain ⟨allEdges, two⟩ := middle w wu wv ⟨e, hit⟩
    obtain ⟨f, fv⟩ := Finset.card_pos.mp (by rw [endpoint v (.inr rfl)]; decide :
      0 < (incident ends s v).card)
    have fs := sub v fv
    have fw : f ∈ incident ends s w := allEdges.symm ▸ fs
    refine .inr ⟨two, by omega, w, wu, wv, e, es, f, fs, ?_, ew, ?_⟩
    · intro h
      subst f
      have h' := (Finset.mem_filter.mp fv).2
      rcases ew with eq | eq <;> simp [eq, Ne.symm distinct, Ne.symm wv] at h'
    · have x := (Finset.mem_filter.mp fw).2
      have y := (Finset.mem_filter.mp fv).2
      unfold joins
      rcases x with a | a <;> rcases y with b | b
      · exact False.elim (wv (a.trans b.symm))
      · exact .inl (by rw [a, b])
      · exact .inr (by rw [a, b])
      · exact False.elim (wv (a.trans b.symm))

/-- The price in rule.py. Its first term counts membership in the
selected edge set. The second term charges a nonzero colour residue. -/
def fee (z : ℤ) : ℤ := z % 2 + (if z % 3 = 0 then 0 else 1)

/-- The strict write on a blank central link changes the selected edge
count by one and leaves one unit to place on a weak single. -/
theorem strict_zero :
    (3 : ℤ) % 2 = 1 ∧ 2 + fee 0 - fee 3 = 1 := by decide

/-- For a weak transfer in either orientation the change is 3 modulo 6.
The parity flips at each end and the colour term cannot change. -/
theorem weak_step (z z' b b' : ℤ)
    (turn : z' = (z + 3) % 6)
    (pay : b' = b + fee z - fee z') :
    z' % 2 = 1 - z % 2 ∧ z' % 3 = z % 3 ∧
    z' % 2 + b' = z % 2 + b := by
  have keep : z' % 3 = z % 3 := by omega
  unfold fee at pay
  rw [keep] at pay
  omega

/-- A colour transfer changes neither the weak edge selection nor the
weak balance. The moving credit belongs to the colour in this case. -/
theorem colour_step (z z' k : ℤ) (turn : z' = (z + 2*k) % 6) :
    z' % 2 = z % 2 := by omega

/-- A weak single carrying zero can only move along a selected link,
where it recovers one unit. This is a necessary payment condition. -/
theorem uncredited (z z' b' : ℤ) (turn : z' = (z + 3) % 6)
    (pay : b' = 0 + fee z - fee z') (funded : 0 ≤ b') :
    z % 2 = 1 ∧ b' = 1 := by
  have h := weak_step z z' 0 b' turn pay
  omega

assert_no_sorry uncredited
assert_no_sorry strict_zero
assert_no_sorry weak_step
assert_no_sorry colour_step
assert_no_sorry weak_path
end ReciprocalSeamV4.Centre
