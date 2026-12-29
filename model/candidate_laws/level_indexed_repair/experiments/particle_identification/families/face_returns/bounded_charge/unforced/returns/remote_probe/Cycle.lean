import Std

/-! First-hit insertion for an ordinary ready two-cycle. A hand counts past
issues. The chart supplies the corresponding door sequence (period three
in the experiment). Stocks are simultaneous balances, and a payer needs
at least two units. The chart's sink never appears as a legal payer in
the application. LeastAction.lean in photon/static_response/target_work/
paired_releases supplies uniqueness of the completed issue counts. -/

namespace ReadyCycle

variable {V : Type} [DecidableEq V]

structure Bank (V : Type) where
  stock : V → Int
  hand : V → Nat

def advanceHand (h : V → Nat) (x : V) : V → Nat :=
  fun v => h v + if v = x then 1 else 0

def popped (s : Bank V) (a b : V) : Bank V :=
  ⟨s.stock, advanceHand (advanceHand s.hand a) b⟩

def pay (door : V → Nat → V) (s : Bank V) (x : V) : Bank V :=
  let y := door x (s.hand x)
  ⟨fun v => s.stock v - (if v = x then 1 else 0) + (if v = y then 1 else 0),
   advanceHand s.hand x⟩

def run (door : V → Nat → V) (s : Bank V) : List V → Bank V
  | [] => s
  | x :: xs => run door (pay door s x) xs

def legal (door : V → Nat → V) (s : Bank V) : List V → Prop
  | [] => True
  | x :: xs => 2 ≤ s.stock x ∧ legal door (pay door s x) xs

theorem skip (door : V → Nat → V) (s : Bank V) (a b x : V)
    (ha : x ≠ a) (hb : x ≠ b) :
    pay door (popped s a b) x = popped (pay door s x) a b := by
  have handEq : (popped s a b).hand x = s.hand x := by
    simp [popped, advanceHand, ha, hb]
  unfold pay
  rw [handEq]
  change Bank.mk _ _ = Bank.mk _ _
  congr 1
  funext v
  simp only [popped, advanceHand]
  omega

/-- Any finite prefix avoiding both payers has the same receipts and stocks
and preserves both unconsumed hand advances. In particular the same prefixes
are legally payable in either preparation. -/
theorem avoidingPrefix (door : V → Nat → V) (s : Bank V) (a b : V)
    (xs : List V) (avoid : ∀ x ∈ xs, x ≠ a ∧ x ≠ b) :
    run door (popped s a b) xs = popped (run door s xs) a b ∧
    (legal door (popped s a b) xs ↔ legal door s xs) := by
  induction xs generalizing s with
  | nil => exact ⟨rfl, Iff.rfl⟩
  | cons x xs ih =>
    obtain ⟨ha, hb⟩ := avoid x (by simp)
    have tail := ih (pay door s x) (fun y hy => avoid y (by simp [hy]))
    simp only [run, legal]
    rw [skip door s a b x ha hb]
    exact ⟨tail.1, and_congr_right (fun _ : 2 ≤ s.stock x => tail.2)⟩

/-- At the first incident payer a, the earlier run can insert two legal
payments before resuming any given later suffix. All stock balances are
restored exactly, and the resulting hand is the later hand at every site.
Swap the names a and b for entry at the other endpoint. -/
theorem insert (door : V → Nat → V) (s : Bank V) (a b : V)
    (different : b ≠ a) (ab : door a (s.hand a) = b)
    (ba : door b (s.hand b) = a) (one : 1 ≤ s.stock b)
    (two : 2 ≤ s.stock a) (xs : List V) :
    run door s (a :: b :: xs) = run door (popped s a b) xs ∧
    (legal door s (a :: b :: xs) ↔ legal door (popped s a b) xs) := by
  have returnDoor : door b ((pay door s a).hand b) = a := by
    simpa [pay, advanceHand, different] using ba
  have enabled : 2 ≤ (pay door s a).stock b := by
    simp [pay, ab, different]
    omega
  have same : pay door (pay door s a) b = popped s a b := by
    unfold pay
    simp only [ab] at *
    change Bank.mk _ _ = Bank.mk _ _
    congr 1
    funext v
    simp [pay, advanceHand, different] at returnDoor
    simp [advanceHand, different, ba]
  simp only [run, legal, same, two, enabled, true_and, and_self, iff_self]

end ReadyCycle
