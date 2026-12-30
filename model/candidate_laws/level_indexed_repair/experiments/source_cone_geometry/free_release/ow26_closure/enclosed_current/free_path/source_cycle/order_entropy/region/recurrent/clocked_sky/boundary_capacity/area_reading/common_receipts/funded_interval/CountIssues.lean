import Mathlib.Tactic

/-! A leaf of the four-home aperture issues cyclically through three numbered
doors. Exactly one door leads to the centre. Both phase readings name the
*last used* door. All matching centre receipts on this interval are enrolled.
Funding recovery additionally needs the measured leaf balance. -/
namespace OPH.LevelIndexedRepair.FundedInterval

/-- Count returns among the first n issues after the last used door s. -/
def returns (s d : ℕ) : ℕ → ℕ
  | 0 => 0
  | n + 1 => returns s d n + if (s + n + 1) % 3 = d then 1 else 0

/-- Residue measured from the opening and closing last-door readings. -/
def phaseAdvance (s t : ℕ) := (t + 3 - s) % 3

private theorem three_issues (s d n : ℕ) (hd : d < 3) :
    returns s d (n + 3) = returns s d n + 1 := by
  simp only [returns]
  split <;> split <;> split <;> omega

private theorem blocks (s d q m : ℕ) (hd : d < 3) :
    returns s d (3 * q + m) = q + returns s d m := by
  induction q with
  | zero => simp
  | succ q ih =>
    rw [show 3 * (q + 1) + m = (3 * q + m) + 3 by omega, three_issues, ih]
    omega
    exact hd

theorem remainder_returns_at_most_one (s d m : ℕ) (hm : m < 3) :
    returns s d m ≤ 1 := by
  interval_cases m <;> simp only [returns] <;> (repeat' split) <;> omega

/-- Reconstruct the number of issues from the two last doors and the returns
actually counted by the centre. The correction b counts the returning door
among the first m subsequent issues, so it is either zero or one. -/
def issuesFrom (s t d r : ℕ) :=
  let m := phaseAdvance s t
  3 * (r - returns s d m) + m

theorem recover_issues (s t d n r : ℕ) (hs : s < 3) (hd : d < 3)
    (ht : t = (s + n) % 3) (hr : r = returns s d n) :
    issuesFrom s t d r = n := by
  have hm : phaseAdvance s t = n % 3 := by
    unfold phaseAdvance
    omega
  have hcount := blocks s d (n / 3) (n % 3) hd
  rw [show 3 * (n / 3) + n % 3 = n by omega] at hcount
  change 3 * (r - returns s d (phaseAdvance s t)) + phaseAdvance s t = n
  rw [hm]
  omega

/-- Equal observed returns and equal observed final phases admit one count. -/
theorem issues_unique (s t d n₁ n₂ r : ℕ) (hs : s < 3) (hd : d < 3)
    (ht₁ : t = (s + n₁) % 3) (hr₁ : r = returns s d n₁)
    (ht₂ : t = (s + n₂) % 3) (hr₂ : r = returns s d n₂) :
    n₁ = n₂ :=
  (recover_issues s t d n₁ r hs hd ht₁ hr₁).symm.trans
    (recover_issues s t d n₂ r hs hd ht₂ hr₂)

/-- The nonnegative grant follows from the same count once incoming centre
payments and both endpoint stocks exhaust the local funding balance. -/
theorem recover_grant (s t d n r incoming stockBefore stockAfter grant : ℕ)
    (hs : s < 3) (hd : d < 3) (ht : t = (s + n) % 3) (hr : r = returns s d n)
    (balance : stockBefore + grant + incoming = stockAfter + n) :
    stockAfter + issuesFrom s t d r - (stockBefore + incoming) = grant := by
  rw [recover_issues s t d n r hs hd ht hr]
  omega

end OPH.LevelIndexedRepair.FundedInterval
