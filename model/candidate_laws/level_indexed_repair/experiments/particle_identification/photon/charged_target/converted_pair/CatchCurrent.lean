import Mathlib

/-! Three net spoke currents determined by three oriented face differences
and the independently measured net gain from the spokes at their common home. -/
namespace OPH.CatchCurrent

theorem net_currents (l d r a b c s : ℤ)
    (faces : a = l-r ∧ b = d-l ∧ c = r-d) (stock : s = l+d+r) :
    a+b+c=0 ∧ 3*l=s+a-b ∧ 3*d=s+b-c ∧ 3*r=s+c-a := by
  obtain ⟨rfl,rfl,rfl⟩ := faces
  subst s
  constructor
  · ring
  constructor
  · ring
  constructor <;> ring

/-- Integral inverse and the consistency conditions on arbitrary meter readings. -/
theorem reconstructible (a b c s : ℤ) :
    (∃ l d r : ℤ, a=l-r ∧ b=d-l ∧ c=r-d ∧ s=l+d+r) ↔
      a+b+c=0 ∧ 3 ∣ s+a-b := by
  constructor
  · rintro ⟨l,d,r,rfl,rfl,rfl,rfl⟩
    exact ⟨by ring, ⟨l, by ring⟩⟩
  · rintro ⟨total,l,hl⟩
    exact ⟨l,l+b,l-a,by omega,by omega,by omega,by omega⟩

theorem unique (l d r l' d' r' : ℤ)
    (a : l-r=l'-r') (b : d-l=d'-l') (s : l+d+r=l'+d'+r') :
    l=l' ∧ d=d' ∧ r=r' := by omega

/-- Count issues to the door k positions past the opening ready door. -/
def issuesTo (m k : ℕ) : ℕ :=
  match m with
  | 0 => 0
  | n+1 => issuesTo n k + if n%3=k then 1 else 0

theorem cyclic_outgoing (m k : ℕ) (hk : k<3) :
    issuesTo m k = m/3 + (if k < m%3 then 1 else 0) := by
  induction m with
  | zero => simp [issuesTo]
  | succ n ih =>
    rw [issuesTo, ih]
    split_ifs <;> omega

/-- Affordably priced initial door and a complete issue count give the
outgoing book; taking the difference back gives all incoming counts. -/
theorem recover_arrivals (into out net : ℤ) (balance : net=into-out) :
    into=net+out := by omega

end OPH.CatchCurrent
