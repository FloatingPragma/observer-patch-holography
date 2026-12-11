import Mathlib.Tactic

namespace ReciprocalSeam.LeptonIdentification

/-- No assignment made from a particular menu of records can distinguish two
sources whose complete responses on that menu agree. -/
theorem same_readings {Source Receipt Name : Type*} (read : Source → Receipt)
    (name : Receipt → Name) {a b : Source} (h : read a = read b) :
    name (read a) = name (read b) := congrArg name h

/-- Positive fundamental constituents, colour triality zero, and hypercharge
minus one half. The double at a site counts as two weak constituents. -/
theorem charged_doublet_inventory (colour weak k : ℕ)
    (triality : colour = 3*k) (hypercharge : 2*colour + 3 = 3*weak) :
    weak = 2*k+1 ∧ colour+weak = 5*k+1 := by omega

section Cascade
variable {Class : Type*}

/-- A two-step decay between independently identified carriers on an acyclic
reaction ledger supplies three distinct classes. No mass values enter. -/
theorem distinct_parents {edge : Class → Class → Prop} {rank : Class → ℕ}
    (drops : ∀ {x y}, edge x y → rank y < rank x) {a b c : Class}
    (ab : edge a b) (bc : edge b c) : a ≠ b ∧ b ≠ c ∧ a ≠ c := by
  have h₁ := drops ab
  have h₂ := drops bc
  constructor
  · rintro rfl
    omega
  constructor
  · rintro rfl
    omega
  · rintro rfl
    omega

private theorem covers [Fintype Class] {a b c : Class} (cap : Fintype.card Class ≤ 3)
    (hab : a ≠ b) (hbc : b ≠ c) (hac : a ≠ c) (z : Class) :
    z = a ∨ z = b ∨ z = c := by
  classical
  by_contra miss
  push Not at miss
  obtain ⟨hza, hzb, hzc⟩ := miss
  have four : ({z,a,b,c} : Finset Class).card = 4 := by
    simp [hza,hzb,hzc,hab,hbc,hac]
  have small := Finset.card_le_univ ({z,a,b,c} : Finset Class)
  omega

/-- In a closed sector with an independently established ceiling of three
classes, every resolved two-step decay has the same ordered parent,
intermediate and terminal class. This compares entire observer-equivalence
classes, never individual vertices in a detector. -/
theorem unique_cascade [Fintype Class] {edge : Class → Class → Prop} {rank : Class → ℕ}
    (cap : Fintype.card Class ≤ 3)
    (drops : ∀ {x y}, edge x y → rank y < rank x) {a b c u v w : Class}
    (ab : edge a b) (bc : edge b c) (uv : edge u v) (vw : edge v w) :
    u = a ∧ v = b ∧ w = c := by
  obtain ⟨hab,hbc,hac⟩ := distinct_parents (edge := edge) (rank := rank)
    (a := a) (b := b) (c := c) (fun e => drops e) ab bc
  have choices := covers (a := a) (b := b) (c := c) cap hab hbc hac
  have h₁ := drops ab
  have h₂ := drops bc
  have h₃ := drops uv
  have h₄ := drops vw
  rcases choices u with hu | hu | hu <;>
    rcases choices v with hv | hv | hv <;>
    rcases choices w with hw | hw | hw <;>
    subst u <;> subst v <;> subst w <;>
    first | exact ⟨rfl,rfl,rfl⟩ | exfalso; omega

end Cascade
end ReciprocalSeam.LeptonIdentification
