import Mathlib.Tactic

namespace SourceWork

/-- The opening pilot transfers one unit. One resident remains after every paid issue. -/
theorem payments_after_marker (s : ℕ) : min ((s + 1) - 1) 2 = min s 2 := by omega

/-- A single confirmed issue between the two marks is an exact stock measurement. -/
theorem one_issue {s : ℕ} (h : min s 2 = 1) : s = 1 := by omega

/-- Count local receipts and issues over the *science* interval on its own opening. -/
theorem grants_from_priced_ends {before after grants receipts issues : ℕ}
    (account : before + grants + receipts = after + issues)
    (opening : min before 2 = 1) (closing : min after 2 = 1) :
    grants + receipts = issues := by
  have := one_issue opening
  have := one_issue closing
  omega

/-- One remaining resident suffices for the one-sided bound at an earlier prefix. -/
theorem prefix_bound {remaining grants receipts issues : ℕ}
    (account : 1 + grants + receipts = remaining + issues)
    (resident : 1 ≤ remaining) : issues ≤ grants + receipts := by omega

end SourceWork
