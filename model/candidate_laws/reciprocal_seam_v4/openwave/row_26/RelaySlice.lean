import Mathlib.Data.Int.Basic
import Mathlib.Util.AssertNoSorry

/-! Ideal five-write relay schedule. B and T are doubled integer offsets
and cuts. The first t on each edge is unwrapped to the next occurrence.
For a finite history restrict to events and cuts in the common record range.
This checks agreement on inclusion of shared events, not equality of their
two timestamps or a physical elapsed-time interpretation. -/

namespace ReciprocalSeam.RelaySlice

def start (t B d : ℤ) : ℤ := 2*t + B - d

def count (T B : ℤ) : ℤ := (T - B) / 2

/-- On this edge both endpoint readings of the shared event fall strictly
inside one five-unit interval, whose end starts the next edge interval. -/
theorem relay (t t' B C d e : ℤ) (hd : 1 ≤ d ∧ d ≤ 4)
    (he : 1 ≤ e ∧ e ≤ 4) (off : C - B = 5 - d - e) (next : t' = t + e) :
    let z := start t B d
    (z < 2*t + B ∧ 2*t + B < z + 5) ∧
    (z < 2*t + C ∧ 2*t + C < z + 5) ∧ start t' C e = z + 5 := by
  unfold start
  dsimp
  omega

/-- Adjacent relay equations determine the unwrapped edge starts. -/
theorem route (t B d : ℕ → ℤ)
    (next : ∀ i, t (i+1) = t i + d (i+1))
    (off : ∀ i, B (i+1) - B i = 5 - d i - d (i+1)) (i : ℕ) :
    start (t i) (B i) (d i) = start (t 0) (B 0) (d 0) + 5*(i : ℤ) := by
  unfold start
  induction i with
  | zero => omega
  | succ i ih =>
    have h := next i
    have g := off i
    omega

/-- At every cut k, each endpoint includes repetition n exactly when
its common interval i + 2n has finished. Integer division rounds down. -/
theorem no_split (z i k n t B C d e : ℤ)
    (hd : 1 ≤ d ∧ d ≤ 4) (he : 1 ≤ e ∧ e ≤ 4)
    (off : C - B = 5 - d - e) (aligned : start t B d = z + 5*i) :
    (t + 5*n ≤ count (z + 5*k) B ↔ i + 2*n < k) ∧
    (t + 5*n ≤ count (z + 5*k) C ↔ i + 2*n < k) := by
  unfold start at aligned
  unfold count
  omega

/-- A contact with first endpoint B is newly included between successive
cuts k and k+1 just on the parity of i. The same holds at C by no_split. -/
theorem parity (z i k t B d : ℤ) (hd : 1 ≤ d ∧ d ≤ 4)
    (aligned : start t B d = z + 5*i) :
    (∃ n : ℤ, count (z + 5*k) B < t + 5*n ∧
      t + 5*n ≤ count (z + 5*(k+1)) B) ↔ (k-i) % 2 = 0 := by
  unfold start at aligned
  unfold count
  constructor
  · rintro ⟨n, h⟩
    omega
  · intro h
    exact ⟨(k-i)/2, by omega⟩

/-- A half-period cut advances by two or three raw records.
Two successive advances give exactly one local period. -/
theorem advance (T B : ℤ) :
    (count (T+5) B - count T B = 2 ∨ count (T+5) B - count T B = 3) ∧
    count (T+10) B = count T B + 5 := by
  unfold count
  omega

assert_no_sorry relay
assert_no_sorry route
assert_no_sorry no_split
assert_no_sorry parity
assert_no_sorry advance

end ReciprocalSeam.RelaySlice
