import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic

namespace OPH.RangingCapacity

/-- Fixed starting hand. Bias 2 denotes the first door paid in the cycle,
1 the next, 0 the last. A full three issues use each door exactly once. -/
def port (u : ℕ) (bias : Fin 3) := (u + bias.val) / 3

theorem port_mono (bias : Fin 3) {u v : ℕ} (h : u ≤ v) :
    port u bias ≤ port v bias := by unfold port; omega

theorem port_full (u : ℕ) (bias : Fin 3) :
    port (u+3) bias = port u bias + 1 := by unfold port; omega

theorem each_door_per_full_turn (n : ℕ) (bias : Fin 3) :
    port (3*n) bias = n := by unfold port; omega

variable {H : Type*}

/-- Each registered incoming contact identifies a payer and a door bias. -/
abbrev Ports (H : Type*) := H → Finset (H × Fin 3)

def arrivals (ins : Ports H) (U : H → ℕ) (v : H) :=
  ∑ e ∈ ins v, port (U e.1) e.2

theorem arrivals_mono (ins : Ports H) {U V : H → ℕ} (h : ∀ v, U v ≤ V v) (v : H) :
    arrivals ins U v ≤ arrivals ins V v :=
  Finset.sum_le_sum fun e _ => port_mono _ (h e.1)

/-- Grant means cumulative admitted grants plus the opening spendable surplus.
A common visit lane spends at most three per active home and retains the reserve.
The native bipartite lanes receive only from the opposite lane. -/
def step (ins : Ports H) (lane : H → Bool) (grant U : H → ℕ) (v : H) :=
  if lane v then min (U v+3) (grant v+arrivals ins U v) else U v

/-- U is the number previously issued. Cash remaining above the resident
reserve is budget - U. This is the native service rule on admissible books. -/
theorem native_visit {U budget : ℕ} (available : U ≤ budget) :
    U + min 3 (budget-U) = min (U+3) budget := by omega

theorem step_mono (ins : Ports H) (lane : H → Bool) {grant more U V : H → ℕ}
    (hg : ∀ v, grant v ≤ more v) (hu : ∀ v, U v ≤ V v) (v : H) :
    step ins lane grant U v ≤ step ins lane more V v := by
  by_cases active : lane v
  · simpa [step, active] using min_le_min (Nat.add_le_add_right (hu v) 3)
      (Nat.add_le_add (hg v) (arrivals_mono ins hu v))
  · simpa [step, active] using hu v

def run (ins : Ports H) (lane : ℕ → H → Bool) (grant : ℕ → H → ℕ) : ℕ → H → ℕ
  | 0 => fun _ => 0
  | n+1 => step ins (lane n) (grant n) (run ins lane grant n)

theorem run_mono (ins : Ports H) (lane : ℕ → H → Bool) {grant more : ℕ → H → ℕ}
    (hg : ∀ k v, grant k v ≤ more k v) (n : ℕ) (v : H) :
    run ins lane grant n v ≤ run ins lane more n v := by
  induction n generalizing v with
  | zero => rfl
  | succ n ih => exact step_mono ins (lane n) (hg n) ih v

theorem every_contact_every_cut (ins : Ports H) (lane : ℕ → H → Bool)
    {grant more : ℕ → H → ℕ} (hg : ∀ k v, grant k v ≤ more k v)
    (n : ℕ) (v : H) (bias : Fin 3) :
    port (run ins lane grant n v) bias ≤ port (run ins lane more n v) bias :=
  port_mono bias (run_mono ins lane hg n v)

/-- At a fixed position in a receiver's priority order, a door count is
either its previous or its updated cut, according to whether it was processed.
Independently funded reference receipts fix that position in both trials. -/
theorem prefix_at_reference (ins : Ports H) (lane : ℕ → H → Bool)
    {grant more : ℕ → H → ℕ} (hg : ∀ k v, grant k v ≤ more k v)
    (n : ℕ) (v : H) (bias : Fin 3) (alreadyProcessed : Bool) :
    let cut := if alreadyProcessed then n+1 else n
    port (run ins lane grant cut v) bias ≤ port (run ins lane more cut v) bias :=
  every_contact_every_cut ins lane hg _ v bias

/-- If a weaker reply first gained a contact against the quiet trial by some
reference, a stronger reply is already distinguishable by that reference. -/
theorem detected_by_reference {quiet weak strong : ℕ}
    (detected : quiet < weak) (ordered : weak ≤ strong) : quiet < strong :=
  lt_of_lt_of_le detected ordered

def visits (lane : ℕ → H → Bool) (v : H) : ℕ → ℕ
  | 0 => 0
  | n+1 => visits lane v n + if lane n v then 1 else 0

theorem visits_mono (lane : ℕ → H → Bool) (v : H) : Monotone (visits lane v) :=
  monotone_nat_of_le_succ fun n => by simp [visits]

/-- Three spendable units per remaining visit suffice even if no further payment
arrives. Grants at the other homes, including all traffic back to v, are arbitrary. -/
theorem saturated (ins : Ports H) (lane : ℕ → H → Bool) (grant : ℕ → H → ℕ)
    (v : H) (n M : ℕ) (cap : visits lane v n ≤ M)
    (funded : ∀ k < n, 3*M ≤ grant k v) :
    run ins lane grant n v = 3*visits lane v n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    have prev := ih (le_trans (visits_mono lane v (Nat.le_succ n)) cap)
      (fun k hk => funded k (by omega))
    have reserve := funded n (Nat.lt_succ_self n)
    cases h : lane n v
    · simpa [run, step, visits, h] using prev
    · simp [run, step, visits, h, prev]
      simp [visits, h] at cap
      omega

/-- Two saturated reply sizes from the same alarm produce identical cumulative
sends everywhere, up to the horizon. The other mounted inputs remain common. -/
theorem saturated_same_network (ins : Ports H) (lane : ℕ → H → Bool)
    (grant more : ℕ → H → ℕ) (s : H) (n M : ℕ) (cap : visits lane s n ≤ M)
    (common : ∀ k < n, ∀ v, v ≠ s → grant k v = more k v)
    (first : ∀ k < n, 3*M ≤ grant k s) (second : ∀ k < n, 3*M ≤ more k s) :
    run ins lane grant n = run ins lane more n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    have prev := ih (le_trans (visits_mono lane s (Nat.le_succ n)) cap)
      (fun k hk => common k (by omega)) (fun k hk => first k (by omega))
      (fun k hk => second k (by omega))
    funext v
    by_cases h : v=s
    · subst v
      rw [saturated ins lane grant s (n+1) M cap first,
        saturated ins lane more s (n+1) M cap second]
    · simp only [run, step, prev, common n (Nat.lt_succ_self n) v h]

end OPH.RangingCapacity
