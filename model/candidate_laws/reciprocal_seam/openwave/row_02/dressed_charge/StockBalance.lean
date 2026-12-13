import Lean

/-!
A donor and a receiver compare differences after subtracting the signed
electric work. All energies use the same calibration and the same chambers.
-/
namespace ReciprocalSeam.StockBalance

variable {R : Type} [Lean.Grind.CommRing R]

def transfer (a b : Nat → R) (n m : Nat) : R :=
  (b (m+1) - b m) - (a (n+1) - a n)

def total (d : Nat → R) : Nat → R
  | 0 => 0
  | n+1 => total d n + d n

/-- Only the two endpoint prices survive a complete donor sweep. -/
theorem sweep (a b : Nat → R) (m k : Nat) :
    total (fun n => transfer a b n m) k =
      total (fun _ => b (m+1) - b m) k - (a k - a 0) := by
  induction k with
  | zero => simp only [total] <;> grind
  | succ k ih =>
    rw [total, ih, transfer, total]
    grind

/-- The measured first row and first column predict every other transfer. -/
theorem rectangle (a b : Nat → R) (n m : Nat) :
    transfer a b n m =
      transfer a b n 0 + transfer a b 0 m - transfer a b 0 0 := by
  unfold transfer
  grind

/-- The measured transfers leave exactly one common shift in the
addition prices at the two stations. -/
theorem indistinguishable (a b u v : Nat → R) (k : Nat) :
    (∀ n m, n < k → m < k → transfer a b n m = transfer u v n m) ↔
      ∃ c : R, ∀ n, n < k →
        u (n+1) - u n = a (n+1) - a n + c ∧
        v (n+1) - v n = b (n+1) - b n + c := by
  constructor
  · intro h
    refine ⟨(u 1 - u 0) - (a 1 - a 0), ?_⟩
    intro n hn
    have x := h 0 n (by omega) hn
    have y := h n n hn hn
    unfold transfer at x y
    have hb : v (n+1) - v n = b (n+1) - b n + ((u 1 - u 0) - (a 1 - a 0)) := by
      grind
    exact ⟨by rw [hb] at y; grind, hb⟩
  · rintro ⟨c, h⟩ n m hn hm
    unfold transfer
    rw [(h m hm).2, (h n hn).1]
    grind

end ReciprocalSeam.StockBalance
