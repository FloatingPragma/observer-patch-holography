import Mathlib.Tactic.Abel
import Mathlib.Algebra.Module.NatInt

/-! Additive turns on seven working stations with grounded exterior.
The phase group can be the circle. No station is assigned electric charge. -/
namespace OPH.OpticalTurn

variable {G : Type*} [AddCommGroup G]

/-- One complete turn at each station equals the sum at its payees.
Exterior payees contribute the zero of the measured phase group. -/
def FullTurns (t m z d w c n : G) : Prop :=
  3 • t = c ∧ 3 • m = c ∧ 3 • z = c + n ∧ 3 • d = n ∧ 3 • w = n ∧
  3 • c = t + m + z ∧ 3 • n = z + d + w

private theorem opposed {a b : G} (h : a + b = 0) : a = -b := by
  calc a = (a + b) - b := by abel
       _ = -b := by simp [h]

/-- Five full-turn comparisons suffice. The M and Z full turns can be held
out. The remaining parameter can vanish; a separate reading tests this. -/
theorem five_readings {t m z d w c n : G} (ht : 3 • t = c)
    (hd : 3 • d = n) (hw : 3 • w = n) (hc : 3 • c = t + m + z)
    (hn : 3 • n = z + d + w) (blank : w = 0) (htd : t + d = 0) :
    3 • d = 0 ∧ t = -d ∧ m = 2 • d ∧ z = -d ∧ w = 0 ∧ c = 0 ∧ n = 0 := by
  subst w
  have n0 : n = 0 := by simpa using hw.symm
  rw [n0] at hd hn
  have tz := opposed htd
  have zz : z = -d := opposed (by simpa using hn.symm)
  have c0 : c = 0 := by simpa [tz, hd] using ht.symm
  have m0 : m = 2 • d := by
    calc m = (t + m + z) - t - z := by abel
         _ = 2 • d := by rw [← hc, c0, tz, zz]; simp [two_nsmul]
  exact ⟨hd, tz, m0, zz, rfl, c0, n0⟩

/-- The W blank and the joint T,D blank select exactly this family. -/
theorem classify (t m z d w c n : G) :
    (FullTurns t m z d w c n ∧ w = 0 ∧ t + d = 0) ↔
    (3 • d = 0 ∧ t = -d ∧ m = 2 • d ∧ z = -d ∧ w = 0 ∧ c = 0 ∧ n = 0) := by
  constructor
  · rintro ⟨⟨ht, _, _, hd, hw, hc, hn⟩, blank, htd⟩
    exact five_readings ht hd hw hc hn blank htd
  · rintro ⟨hd, rfl, rfl, rfl, rfl, rfl, rfl⟩
    refine ⟨?_, rfl, by simp⟩
    simp [FullTurns, two_nsmul, smul_add, hd]

/-- After checking the W blank the D response already determines Z.
Comparing T directly with Z can replace preparing the T,D joint blank. -/
theorem substitute_probe {t m z d w c n : G} (balance : FullTurns t m z d w c n)
    (blank : w = 0) : t = z ↔ t + d = 0 := by
  obtain ⟨_, _, _, _, hw, _, hn⟩ := balance
  have n0 : n = 0 := by simpa [blank] using hw.symm
  have zz : z = -d := opposed (by simpa [blank, n0] using hn.symm)
  constructor
  · intro h; simp [h, zz]
  · intro h; exact (opposed h).trans zz.symm

/-- On the selected phase family M and T have identical readings.
Distinguishing two units from minus one requires another observable. -/
theorem two_turn_alias {d : G} (hd : 3 • d = 0) : 2 • d = -d := by
  calc 2 • d = 3 • d - d := by abel
       _ = -d := by simp [hd]

/-- On the order-three subgroup T, D and W may be varied independently
before the two blanks. This supplies explicit controls for dropping either. -/
theorem third_controls (t d w : G) (ht : 3 • t = 0) (hd : 3 • d = 0) (hw : 3 • w = 0) :
    FullTurns t (-t + d + w) (-(d + w)) d w 0 0 := by
  unfold FullTurns
  refine ⟨ht, ?_, ?_, hd, hw, ?_, ?_⟩
  · simp [smul_add, ht, hd, hw]
  · simp [smul_add, hd, hw]
  · simp only [nsmul_zero]; abel
  · simp only [nsmul_zero]; abel

end OPH.OpticalTurn
