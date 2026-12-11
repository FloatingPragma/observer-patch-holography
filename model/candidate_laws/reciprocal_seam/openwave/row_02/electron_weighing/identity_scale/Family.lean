import Lean

/- A complete word read is indexed by the holder and its electric winding.
   The matrix equations encode commutation with word projectors and invariance
   under actual (possibly address-periodic) permutations of these words. -/
namespace ReciprocalSeam.ElectronWeighing

def rimIncrement (n j : Int) : Int :=
  3 * (n / 10 + if j < n % 10 then 1 else 0)

theorem native_single_crossing (n j : Int) (hj : 0 ≤ j) (hj' : j < 10) :
    rimIncrement (n + 1) j - rimIncrement n j = if j = n % 10 then 3 else 0 := by
  unfold rimIncrement
  split <;> split <;> split <;> omega

theorem identify_word (n m : Int) (holder : n % 10 = m % 10)
    (outgoing : rimIncrement n (n % 10) = rimIncrement m (m % 10)) : n = m := by
  simp [rimIncrement] at outgoing
  omega

def addressedSwap (k n : Int) : Int :=
  if n % 10 = k % 10 then n + 1
  else if n % 10 = (k + 1) % 10 then n - 1
  else n

theorem addressedSwap_next (k : Int) : addressedSwap k k = k + 1 := by
  simp [addressedSwap]

theorem addressedSwap_involutive (k n : Int) : addressedSwap k (addressedSwap k n) = n := by
  unfold addressedSwap
  repeat' split
  all_goals omega

theorem constant_on_winding {α : Type} (d : Int → α)
    (step : ∀ i, d i = d (i + 1)) (n : Int) : d n = d 0 := by
  have pos (k : Nat) : d (Int.ofNat k) = d 0 := by
    induction k with
    | zero => rfl
    | succ k ih => exact (step (Int.ofNat k)).symm.trans ih
  have neg (k : Nat) : d (Int.negSucc k) = d 0 := by
    induction k with
    | zero => exact step (-1)
    | succ k ih => exact (step (Int.negSucc (k + 1))).trans ih
  cases n with
  | ofNat k => exact pos k
  | negSucc k => exact neg k

theorem winding_commutant {α : Type} (zero : α) (a : Int → Int → α)
    (sharp : ∀ w i j,
      (if i = w then a i j else zero) = (if j = w then a i j else zero))
    (swap : Int → Int → Int)
    (next : ∀ i, swap i i = i + 1)
    (preserved : ∀ k i j, a (swap k i) (swap k j) = a i j)
    (i j : Int) : a i j = if i = j then a 0 0 else zero := by
  by_cases eq : i = j
  · subst j
    rw [if_pos (Eq.refl i)]
    apply constant_on_winding (fun k => a k k)
    intro k
    simpa only [next] using (preserved k k k).symm
  · have off := sharp i i j
    simpa [eq, Ne.symm eq] using off

theorem native_winding_commutant {α : Type} (zero : α) (a : Int → Int → α)
    (sharp : ∀ w i j,
      (if i = w then a i j else zero) = (if j = w then a i j else zero))
    (preserved : ∀ k i j, a (addressedSwap k i) (addressedSwap k j) = a i j)
    (i j : Int) : a i j = if i = j then a 0 0 else zero :=
  winding_commutant zero a sharp addressedSwap addressedSwap_next preserved i j

theorem finite_path_commutant {α : Type} (zero : α) (a : Nat → Nat → α) (size : Nat)
    (sharp : ∀ w i j, w < size → i < size → j < size →
      (if i = w then a i j else zero) = (if j = w then a i j else zero))
    (step : ∀ k, k + 1 < size → a k k = a (k+1) (k+1))
    (i j : Nat) (hi : i < size) (hj : j < size) :
    a i j = if i = j then a 0 0 else zero := by
  have diag (k : Nat) (hk : k < size) : a k k = a 0 0 := by
    induction k with
    | zero => rfl
    | succ k ih => exact (step k hk).symm.trans (ih (by omega))
  by_cases eq : i = j
  · subst j
    rw [if_pos (Eq.refl i)]
    exact diag i hi
  · simpa [eq, Ne.symm eq] using sharp i i j hi hi hj

end ReciprocalSeam.ElectronWeighing
