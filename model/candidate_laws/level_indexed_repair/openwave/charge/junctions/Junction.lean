import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic

/-! A binary parity calibrated by the paid contacts. A transfer changes the
    ready-door contribution by q(source)-q(target). The separate contact
    calculation establishes exactly which calibrations see zero change. -/

namespace JunctionParity

abbrev Reading (n : Nat) := Fin n → ZMod 2

def handChange {V : Type*} {n : Nat} (q : V → Reading n) : V → List V → Reading n
  | _, [] => 0
  | u, v :: tail => (q u - q v) + handChange q v tail

def terminal {V : Type*} : V → List V → V
  | u, [] => u
  | _, v :: tail => terminal v tail

/-- Each bilateral step conserves the sum of the holder and hand readings. -/
theorem paid_path {V : Type*} {n : Nat} (q : V → Reading n) (u : V) (tail : List V) :
    handChange q u tail + q (terminal u tail) = q u := by
  induction tail generalizing u with
  | nil => simp [handChange, terminal]
  | cons v t ih =>
    simp [handChange, terminal, add_assoc, ih v]

/-- If the contact panel gives every holder the same value, no piece of its
    reading is transferred into the hand offsets along this path. -/
theorem same_unit {V : Type*} {n : Nat} (q : V → Reading n) (u : V) (tail : List V)
    (h : ∀ v ∈ tail, q v = q u) : handChange q u tail = 0 := by
  induction tail generalizing u with
  | nil => rfl
  | cons v vs ih =>
    have hv : q v = q u := h v (by simp)
    have rest : ∀ w ∈ vs, q w = q v := by
      intro w hw
      rw [hv]
      exact h w (List.mem_cons_of_mem _ hw)
    simp [handChange, hv, ih v rest]

/-- Any conserved incoming response that is compared with two equal
    outgoing responses has to be measurable in full in the residual. -/
theorem equal_pair_residual {n : Nat} (before part residual : Reading n)
    (balance : before = part + part + residual) : before = residual := by
  ext i
  have h := congrFun balance i
  change before i = part i + part i + residual i at h
  have twice : part i + part i = 0 := by
    have zero : (2 : ZMod 2) = 0 := by decide
    rw [← two_mul, zero, zero_mul]
  simpa only [twice, zero_add] using h

end JunctionParity
