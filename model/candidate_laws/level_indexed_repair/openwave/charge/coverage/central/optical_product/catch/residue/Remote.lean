import Mathlib.Data.Nat.Basic
import Mathlib.Data.Int.Basic

/-! Common functions of the signed score and O's complete report on
nonnegative X,D,B admissions. Full-book ties and the readable shift are
experimental premises. No additivity of the observer's decoder is assumed. -/
namespace OPH.OpticalRemote

def score (x d : ℕ) : ℕ := 3*x+d
def lineShift (x d b : ℕ) : ℕ := (21*x+8*d+3*b) % 144

def Shared {Y R : Type*} (f : ℕ → Y) (report : ℕ → ℕ → ℕ → R) : Prop :=
  ∃ decode : R → Y, ∀ x d b, f (score x d) = decode (report x d b)

theorem period_three {Y : Type*} {f : ℕ → Y} (period : ∀ k, f (k+3) = f k)
    (k : ℕ) : f k = f (k%3) := by
  induction k using Nat.strong_induction_on with
  | h k ih =>
    by_cases small : k < 3
    · rw [Nat.mod_eq_of_lt small]
    · calc f k = f (k-3) := by simpa only [show k-3+3=k by omega] using period (k-3)
           _ = f ((k-3)%3) := ih _ (by omega)
           _ = f (k%3) := congrArg f (by omega)

theorem signed_line_shift (x d b : ℕ) :
    (score x d + lineShift x d b) % 3 = 0 ∧
    (2 * lineShift x d b) % 3 = score x d % 3 := by
  unfold score lineShift
  omega

/-- Eight B and three D, with k common extra D and the same priming. -/
theorem period_from_books {Y R : Type*} {f : ℕ → Y} {O : ℕ → ℕ → ℕ → R}
    (shared : Shared f O) (tie : ∀ k, O 0 (k+3) 0 = O 0 k 8) :
    ∀ k, f (k+3) = f k := by
  obtain ⟨g, read⟩ := shared
  intro k
  simpa [score] using (read 0 (k+3) 0).trans ((congrArg g (tie k)).trans (read 0 k 8).symm)

/-- On the 144-slot mounting, precisely the functions of s mod 3 are
common to both reports, including when O uses setup and warm-up. -/
theorem line_iff {Y R : Type*} (f : ℕ → Y) (O : ℕ → ℕ → ℕ → R) (shift : R → ℕ)
    (measured : ∀ x d b, shift (O x d b) = lineShift x d b)
    (tie : ∀ k, O 0 (k+3) 0 = O 0 k 8) :
    Shared f O ↔ ∀ k, f k = f (k%3) := by
  constructor
  · exact fun shared => period_three (period_from_books shared tie)
  · intro reduced
    refine ⟨fun o => f ((2 * shift o)%3), ?_⟩
    intro x d b
    change f (score x d) = f ((2 * shift (O x d b)) % 3)
    rw [measured, (signed_line_shift x d b).2]
    exact reduced _

/-- Any translated adjacent-score tie together with period three reaches
all nonnegative scores, including scores below the first adjacent tie. -/
theorem constant_of_adjacent {Y : Type*} {f : ℕ → Y} {a : ℕ}
    (period : ∀ k, f (k+3) = f k) (adj : ∀ k, f (k+a+1) = f (k+a)) :
    ∀ k, f k = f 0 := by
  have same (u v : ℕ) (e : u%3=v%3) : f u = f v :=
    (period_three period u).trans ((congrArg f e).trans (period_three period v).symm)
  have step (k : ℕ) : f (k+1) = f k := calc
    f (k+1) = f (k+2*a+a+1) := same _ _ (by omega)
    _ = f (k+2*a+a) := adj (k+2*a)
    _ = f k := same _ _ (by omega)
  intro k
  induction k with
  | zero => rfl
  | succ k ih => exact (step k).trans ih

/-- The 368-slot O report can share only a constant with the signed score.
The second full-book tie compares 3X+3B with 8D. -/
theorem branch_iff {Y R : Type*} (f : ℕ → Y) (O : ℕ → ℕ → ℕ → R)
    (tie : ∀ k, O 0 (k+3) 0 = O 0 k 8) (next : ∀ k, O 3 k 3 = O 0 (k+8) 0) :
    Shared f O ↔ ∀ k, f k = f 0 := by
  constructor
  · intro shared
    apply constant_of_adjacent (a := 8) (period_from_books shared tie)
    obtain ⟨g, read⟩ := shared
    intro k
    have e := (read 3 k 3).trans ((congrArg g (next k)).trans (read 0 (k+8) 0).symm)
    have left : score 3 k = k+8+1 := by unfold score; omega
    rw [left] at e
    simpa only [score, Nat.mul_zero, Nat.zero_add] using e
  · exact fun hc => ⟨fun _ => f 0, fun _ _ _ => hc _⟩

/-- With seven workers and T driving, 2X+B ties X+2D instead. -/
theorem seven_T {Y R : Type*} {f : ℕ → Y} {O : ℕ → ℕ → ℕ → R}
    (shared : Shared f O) (tie : ∀ k, O 0 (k+3) 0 = O 0 k 8)
    (next : ∀ k, O 2 k 1 = O 1 (k+2) 0) : ∀ k, f k = f 0 := by
  apply constant_of_adjacent (a := 5) (period_from_books shared tie)
  obtain ⟨g, read⟩ := shared
  intro k
  have e := (read 2 k 1).trans ((congrArg g (next k)).trans (read 1 (k+2) 0).symm)
  simpa [score, Nat.add_comm, Nat.add_left_comm, Nat.add_assoc] using e

/-- Signed extra full turns at the six workers, with equal final doors and
equal total O hits (so R makes zero net extra full turns). -/
theorem branch_turns {x d b t u v w r n : ℤ} (tT : 3*t=u) (tB : 3*u=b+t+v)
    (tD : 3*v=d+u+w+n) (tX : 3*w=x+v+r) (tR : 3*r=w) (tN : 3*n=v) (hits : r=0) :
    ∃ i j : ℤ, x=3*i ∧ d= -8*i-3*j ∧ b=3*i+8*j := by
  exact ⟨-n, t, by omega, by omega, by omega⟩

/-- Exact lattice restriction for a tie when the total funding also agrees. -/
theorem equal_total (x d b : ℤ) :
    (x+d+b=0 ∧ ∃ i j : ℤ, x=3*i ∧ d= -8*i-3*j ∧ b=3*i+8*j) ↔
    ∃ k : ℤ, x=15*k ∧ d= -46*k ∧ b=31*k := by
  constructor
  · rintro ⟨_, i, j, _, _, _⟩
    exact ⟨i-2*j, by omega, by omega, by omega⟩
  · rintro ⟨k, _, _, _⟩
    exact ⟨by omega, 5*k, 2*k, by omega, by omega, by omega⟩

/-- Orient a nonzero difference so k is positive. Each arm then costs at
least 46 grants per unit k, with scores at least 45k and 46k respectively.
The primitive 15X+31B versus 46D attains all four lower bounds. -/
theorem equal_total_bounds {x d b X D B k : ℤ} (hk : 0 < k)
    (hX : 0 ≤ X) (hd : 0 ≤ d) (hB : 0 ≤ B)
    (dx : x-X=15*k) (dd : d-D= -46*k) (db : b-B=31*k) :
    45 ≤ 3*x+d ∧ 46 ≤ 3*X+D ∧ 45*k ≤ 3*x+d ∧ 46*k ≤ 3*X+D ∧
    46*k ≤ x+d+b ∧ 46*k ≤ X+D+B ∧ (3*X+D)-(3*x+d)=k := by omega

end OPH.OpticalRemote
