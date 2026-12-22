import Mathlib.Tactic

namespace OPH.MamenasVisser.IndependentGapPairs

/-- Two individual pickup energies can jointly exhaust a marked drop only if
their sum interval meets the independently measured marked interval. -/
theorem two_neutral_gaps_require_nonzero_work
    (drop near far work dlo dhi nlo nhi flo fhi : ℝ)
    (d : dlo ≤ drop ∧ drop ≤ dhi)
    (n : nlo ≤ near ∧ near ≤ nhi)
    (f : flo ≤ far ∧ far ≤ fhi)
    (ledger : drop + work = near + far)
    (miss : nhi + fhi < dlo ∨ dhi < nlo + flo) :
    work ≠ 0 := by
  rcases d with ⟨dl, dh⟩
  rcases n with ⟨nl, nh⟩
  rcases f with ⟨fl, fh⟩
  intro zero
  rcases miss with below | above <;> linarith

theorem work_bound_on_both_collectors
    (drop near far work dlo dhi nlo nhi flo fhi : ℝ)
    (d : dlo ≤ drop ∧ drop ≤ dhi)
    (n : nlo ≤ near ∧ near ≤ nhi)
    (f : flo ≤ far ∧ far ≤ fhi)
    (ledger : drop + work = near + far) :
    nlo + flo - dhi ≤ work ∧ work ≤ nhi + fhi - dlo := by
  rcases d with ⟨dl, dh⟩
  rcases n with ⟨nl, nh⟩
  rcases f with ⟨fl, fh⟩
  constructor <;> linarith

/-- Independently read sector loss, gain and signed flux fix the charge ledger
on the same event as the three energy comparators. -/
theorem signed_daughter_increases_receiver (before after flux : ℤ)
    (ledger : after - before = flux) (one : flux = 1) :
    after = before + 1 := by
  omega

end OPH.MamenasVisser.IndependentGapPairs
