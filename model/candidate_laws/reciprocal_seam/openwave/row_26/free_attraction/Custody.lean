import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.ReciprocalSeam.Custody

/-- P is the symmetric strict partnership. T is the directed booking,
and U its undirected version. These are accepted exchanges only. -/
def U (T : ℕ → ℕ → Prop) (a b : ℕ) : Prop := T a b ∨ T b a

structure Batch (P T : ℕ → ℕ → Prop) : Prop where
  reverse : ∀ {a b}, P a b → P b a
  one_partner : ∀ {a b c}, P a b → P a c → b = c
  one_winner : ∀ {a b c}, U T a b → U T a c → b = c
  reserved : ∀ {a b c}, T a b → P b c → a = c
  lower : ∀ {a b c}, T a b → P a c → a < c

variable {P T : ℕ → ℕ → Prop} {a b c d : ℕ}

theorem turn {s t : ℕ} (h : U T s t) : U T t s := Or.symm h

theorem one_of_two (bch : Batch P T)
    (ab : P a b ∨ U T a b) (ac : P a c ∨ U T a c) (ad : P a d ∨ U T a d) :
    b = c ∨ b = d ∨ c = d := by
  rcases ab with p|t <;> rcases ac with q|v <;> rcases ad with r|w
  · exact .inl (bch.one_partner p q)
  · exact .inl (bch.one_partner p q)
  · exact .inr (.inl (bch.one_partner p r))
  · exact .inr (.inr (bch.one_winner v w))
  · exact .inr (.inr (bch.one_partner q r))
  · exact .inr (.inl (bch.one_winner t w))
  · exact .inl (bch.one_winner t v)
  · exact .inl (bch.one_winner t v)

theorem smaller (bch : Batch P T)
    (hab : U T a b) (hac : P a c) (different : b ≠ c) : a < c := by
  rcases hab with h|h
  · exact bch.lower h hac
  · exact (different (bch.reserved h hac)).elim

/-- A chain of three bonds in the combined graph must backtrack.
Together with degree at most two, all groups contain at most three homes. -/
theorem no_third_step (bch : Batch P T)
    (ab : P a b ∨ U T a b) (bc : P b c ∨ U T b c) (cd : P c d ∨ U T c d) :
    a = c ∨ b = d := by
  by_contra! bad
  rcases bc with link|link
  · rcases ab with p|t
    · exact bad.1 (bch.one_partner (bch.reverse p) link)
    rcases cd with q|v
    · exact bad.2 (bch.one_partner (bch.reverse link) q)
    exact lt_asymm (smaller bch (turn t) link bad.1)
      (smaller bch v (bch.reverse link) (Ne.symm bad.2))
  · rcases ab with p|t
    · rcases cd with q|v
      · rcases link with l|l
        · exact bad.2 (bch.reserved l q)
        · exact bad.1 (bch.reserved l (bch.reverse p)).symm
      · exact bad.2 (bch.one_winner (turn link) v)
    · exact bad.1 (bch.one_winner (turn t) link)

/-- The sealed order on two contacts meeting at b compares the
unshared ballots. Every earlier-to-later chain therefore descends
strictly along each parity subsequence. -/
theorem adjacent_priority (a b c : ℕ) :
    (max a b > max b c ∨ (max a b = max b c ∧ min a b > min b c)) ↔ a > c := by
  omega

assert_no_sorry one_of_two
assert_no_sorry smaller
assert_no_sorry no_third_step
assert_no_sorry adjacent_priority

end OPH.ReciprocalSeam.Custody
