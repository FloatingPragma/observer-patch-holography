import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A comparison is the product of the two local signs recorded on
the same shot. Encode a negative outcome by true. Zero-based grid
indices count INTERVALS. The measured section has seven by six. -/

namespace ReciprocalSeamV4.SideSigns

def reading (l r : ℤ → Bool) (i j : ℤ) : Bool :=
  xor (l (i-j)) (r (i+j))

def Rim (m n : ℕ) (l r : ℤ → Bool) : Prop :=
  ∀ i j : ℤ, 0 ≤ i → i ≤ m → 0 ≤ j → j ≤ n →
    (i=0 ∨ i=m ∨ j=0 ∨ j=n) → l (i-j) = r (i+j)

def Fold (f : ℤ → Bool) (m n : ℕ) : Prop :=
  ∀ t : ℤ, 0 ≤ t → t ≤ n → f (m+t) = f (m-t)

def Parity (f : ℤ → Bool) (b : ℕ) : Prop :=
  ∀ k : ℤ, 0 ≤ k → k ≤ b → f k = f (k%2)

private theorem cut {m n : ℕ} {f : ℤ → Bool}
    (ev : ∀ k, f (-k) = f k)
    (h : m < n) (a : Fold f m n) (b : Fold f n m) :
    Fold f m (n-m) ∧ Fold f (n-m) m := by
  constructor
  · intro t lo hi
    exact a t lo (by omega)
  · intro t lo hi
    have p := b ((m:ℤ)-t) (by omega) (by omega)
    have q := a ((n:ℤ)-t) (by omega) (by omega)
    calc
      _ = f (n-((m:ℤ)-t)) := by congr 1; omega
      _ = f (n+((m:ℤ)-t)) := p.symm
      _ = f (m+((n:ℤ)-t)) := by congr 1; omega
      _ = f (m-((n:ℤ)-t)) := q
      _ = f (-(m-((n:ℤ)-t))) := (ev _).symm
      _ = _ := by congr 1; omega

private theorem extend {m n : ℕ} {f : ℤ → Bool}
    (h : m < n) (b : Fold f n m) (p : Parity f (m+(n-m))) :
    Parity f (m+n) := by
  intro k lo hi
  by_cases w : k ≤ (n:ℤ)
  · exact p k lo (by omega)
  have u := b (k-n) (by omega) (by omega)
  have v := p (n-(k-n)) (by omega) (by omega)
  calc
    _ = f (n+(k-n)) := by congr 1; omega
    _ = f (n-(k-n)) := u
    _ = f ((n-(k-n))%2) := v
    _ = _ := by congr 1; omega

/-- Euclidean subtraction of the two side lengths preserves the
reflection conditions. Relatively prime lengths leave only parity. -/
theorem folded (m n : ℕ) (f : ℤ → Bool)
    (ev : ∀ k, f (-k) = f k)
    (pos : 0<m) (pos' : 0<n) (coprime : Nat.gcd m n=1)
    (a : Fold f m n) (b : Fold f n m) : Parity f (m+n) := by
  rcases lt_trichotomy m n with h|h|h
  · obtain ⟨u,v⟩ := cut ev h a b
    have gcd : Nat.gcd m (n-m)=1 := (Nat.gcd_sub_self_right h.le).trans coprime
    exact extend h b (folded m (n-m) f ev pos (by omega) gcd u v)
  · subst n
    rw [Nat.gcd_self] at coprime
    subst m
    intro k lo hi
    by_cases z : k=2
    · subst k
      exact a 1 (by decide) (by decide)
    · congr 1; omega
  · obtain ⟨u,v⟩ := cut ev h b a
    have gcd : Nat.gcd n (m-n)=1 := by
      rw [Nat.gcd_sub_self_right h.le, Nat.gcd_comm n m, coprime]
    rw [Nat.add_comm]
    exact extend h a (folded n (m-n) f ev pos' (by omega) gcd u v)
termination_by m+n
decreasing_by all_goals omega

private def evenCopy (r : ℤ → Bool) (k : ℤ) := r (if k<0 then -k else k)

private theorem positive (r : ℤ → Bool) (k : ℤ) (h : 0 ≤ k) :
    evenCopy r k = r k := by simp [evenCopy, not_lt.mpr h]

private theorem left {m n : ℕ} {l r : ℤ → Bool} (rim : Rim m n l r)
    (k : ℤ) (lo : -(n:ℤ) ≤ k) (hi : k ≤ m) : evenCopy r k = l k := by
  unfold evenCopy
  split
  · have p := rim 0 (-k) (by omega) (by omega) (by omega) (by omega) (by simp)
    simpa using p.symm
  · have p := rim k 0 (by omega) hi (by omega) (by omega) (by simp)
    simpa using p.symm

theorem agreement {m n : ℕ} (pm : 0<m) (pn : 0<n) (h : Nat.gcd m n=1)
    {l r : ℤ → Bool} (rim : Rim m n l r)
    (i j : ℤ) (a : 0 ≤ i) (b : i ≤ m) (c : 0 ≤ j) (d : j ≤ n) :
    l (i-j) = r (i+j) := by
  have one : Fold (evenCopy r) m n := by
    intro t lo hi
    rw [positive r _ (by omega),left rim _ (by omega) (by omega)]
    exact (rim m t (by omega) (by omega) lo hi (by simp)).symm
  have two : Fold (evenCopy r) n m := by
    intro t lo hi
    have eq : evenCopy r (n-t) = evenCopy r (t-n) := by
      unfold evenCopy
      congr 1
      split_ifs <;> omega
    rw [eq,positive r _ (by omega),left rim _ (by omega) (by omega)]
    rw [add_comm]
    exact (rim t n lo hi (by omega) (by omega) (by simp)).symm
  have even : ∀ k, evenCopy r (-k) = evenCopy r k := by
    intro k
    unfold evenCopy
    congr 1
    split_ifs <;> omega
  have p := folded m n (evenCopy r) even pm pn h one two
  let k := if i-j<0 then -(i-j) else i-j
  have w : 0 ≤ k ∧ k ≤ (↑(m+n):ℤ) ∧ k%2=(i+j)%2 := by
    unfold k
    split <;> omega
  calc
    _ = evenCopy r (i-j) := (left rim _ (by omega) (by omega)).symm
    _ = r k := rfl
    _ = evenCopy r k := (positive r _ w.1).symm
    _ = evenCopy r (k%2) := p k w.1 w.2.1
    _ = evenCopy r ((i+j)%2) := by rw [w.2.2]
    _ = evenCopy r (i+j) := (p _ (by omega) (by omega)).symm
    _ = r (i+j) := positive r _ (by omega)

private theorem compareBits (a b c d : Bool) :
    xor a b = xor c d ↔ xor a c = xor b d := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

/-- No interior measurements are required if the interval counts
are coprime and both records use the same comparison at each site. -/
theorem reconstruct {m n : ℕ} (pm : 0<m) (pn : 0<n) (h : Nat.gcd m n=1)
    (l r l' r' : ℤ → Bool)
    (sides : ∀ i j : ℤ, 0 ≤ i → i ≤ m → 0 ≤ j → j ≤ n →
       (i=0 ∨ i=m ∨ j=0 ∨ j=n) → reading l r i j = reading l' r' i j)
    (i j : ℤ) (a : 0 ≤ i) (b : i ≤ m) (c : 0 ≤ j) (d : j ≤ n) :
    reading l r i j = reading l' r' i j := by
  have rim : Rim m n (fun t => xor (l t) (l' t)) (fun t => xor (r t) (r' t)) := by
    intro s t u v w z edge
    exact (compareBits _ _ _ _).mp (sides s t u v w z edge)
  exact (compareBits _ _ _ _).mpr (agreement pm pn h rim i j a b c d)

/-- The 7 by 7 point control. Two assignments agree on the four sides
and disagree at (1,1). -/
def flip (k : ℤ) := decide (k%12=0)

theorem square : Rim 6 6 flip flip ∧ flip (1-1) ≠ flip (1+1) := by
  constructor
  · intro i j a b c d edge
    simp only [flip, decide_eq_decide]
    omega
  · decide

/-- The rule used by the receiver's linear system, in signed form. -/
theorem diamond (a b c d : ℝ) : (a*c)*(b*d)=(a*d)*(b*c) := by ring

assert_no_sorry folded
assert_no_sorry agreement
assert_no_sorry reconstruct
assert_no_sorry square
assert_no_sorry diamond

end ReciprocalSeamV4.SideSigns
