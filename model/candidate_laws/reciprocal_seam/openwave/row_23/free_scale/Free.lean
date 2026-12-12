import Mathlib.Analysis.Complex.Exponential
import Mathlib.Tactic.Ring

/-!
Two loaded arms, a bridge and no mixing during release. The calibration
gives the two possible bare fluxes, the signed visitor shift, and a
second fixed bridge of magnitude one. The release quantization supplies
the phase factor. Work in the frame that undoes the final permutation.
A fixed common phase and the unchanged spectator factors are omitted.
-/

namespace ReciprocalSeam.OW23.Free

open Complex

/-- True labels the arm that opened with the lower at 481. During this
dwell the first bit records the parity of target swaps to date, and the
second tells whether a colour moved across the bridge. -/
def cost (arm : Bool) (t : Bool × Bool) : ℂ :=
  ((if arm != t.1 then (-2 : ℂ) else 1) + (if t.2 then 1 else 0)) ^ 2 + 1

def masked (p : List (Bool × Bool)) : ℕ :=
  (p.map (fun t => t.1 != t.2)).count true

def sumCost (arm : Bool) (p : List (Bool × Bool)) : ℂ :=
  (p.map (cost arm)).sum

noncomputable def factor (arm : Bool) (p : List (Bool × Bool)) : ℂ :=
  (p.map (fun t => exp (-I * cost arm t / 108))).prod

theorem action (arm : Bool) (p : List (Bool × Bool)) :
    factor arm p = exp (-I * sumCost arm p / 108) := by
  induction p with
  | nil => simp [factor, sumCost]
  | cons t l ih =>
    change exp (-I * cost arm t / 108) * factor arm l =
      exp (-I * (cost arm t + sumCost arm l) / 108)
    rw [ih, ← exp_add]
    congr 1
    ring

/-- A swap and a unit crossing exchange the same two energy readings.
An arbitrary sequence is reduced to its length and a single count. -/
theorem reduction (arm : Bool) (p : List (Bool × Bool)) :
    sumCost arm p = (if arm then (5 : ℂ) else 2) * p.length +
      (if arm then (-3 : ℂ) else 3) * masked p := by
  induction p with
  | nil => simp [sumCost, masked]
  | cons t l ih =>
    change cost arm t + sumCost arm l = _
    rw [ih]
    rcases t with ⟨s, v⟩
    cases arm <;> cases s <;> cases v <;>
      simp [cost, masked] <;> ring

/-- The relative angle is minus this difference divided by 108. -/
theorem gap (p : List (Bool × Bool)) :
    sumCost true p - sumCost false p = 3 * ((p.length : ℂ) - 2 * masked p) := by
  rw [reduction, reduction]
  simp
  ring

/-- The detector can use every joint amplitude, with an arbitrary
untouched reference. It receives no separate log of pulse times. -/
theorem terminal {R Y : Type*} (input : Bool → R → ℂ)
    (read : (Bool → R → ℂ) → Y) (p q : List (Bool × Bool))
    (lengths : p.length = q.length) (counts : masked p = masked q) :
    read (fun b i => factor b p * input b i) =
      read (fun b i => factor b q * input b i) := by
  congr 1
  funext b i
  rw [action, action, reduction, reduction, lengths, counts]

def idle (v : List Bool) := v.map (fun x => (false, x))

/-- In particular no equal-dose pulse placement can be distinguished
on this interface during a free wait, at any finite horizon. -/
theorem idle_terminal {R Y : Type*} (input : Bool → R → ℂ)
    (read : (Bool → R → ℂ) → Y) (v w : List Bool)
    (lengths : v.length = w.length) (dose : v.count true = w.count true) :
    read (fun b i => factor b (idle v) * input b i) =
      read (fun b i => factor b (idle w) * input b i) := by
  apply terminal input read
  · simpa [idle] using lengths
  · simpa [idle, masked, List.map_map, Function.comp_def] using dose

end ReciprocalSeam.OW23.Free
