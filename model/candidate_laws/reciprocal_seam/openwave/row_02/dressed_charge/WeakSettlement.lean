import Lean

/-!
A frequency window for two independently resolved angular sectors.
The spectral alternatives, response tails and sampling error are inputs.
All prices are in the same dimer units. No price per material load is fixed.
-/
namespace ReciprocalSeam.WeakSettlement
open Lean.Grind OrderedRing

variable {F : Type} [CommRing F] [LE F] [LT F] [Std.IsLinearOrder F]
  [Std.LawfulOrderLT F] [OrderedRing F]

structure Line (F : Type) where
  receiver : F
  donor : F
  weight : F
  response : F

def mass (xs : List (Line F)) : F :=
  (xs.map (fun x => x.weight)).sum

def signal (xs : List (Line F)) : F :=
  (xs.map (fun x => x.weight * x.response)).sum

open Classical in
noncomputable def atFloor (k : F) (xs : List (Line F)) : F :=
  (xs.map (fun x => if x.receiver = k ∧ x.donor = k then x.weight else 0)).sum

/-- Each component is either at the floor or above the next allowed price. -/
def allowed (k gap y : F) : Prop := y = k ∨ gap ≤ y

/-- The probability in the window from higher components is bounded by the
leakage calibration. The common switch has unit gain at both ends. -/
theorem leakage (xs : List (Line F)) (k gap high tail : F)
    (floor_le : k ≤ gap) (apart : high < k + gap) (ht : 0 ≤ tail)
    (good : ∀ x ∈ xs, 0 ≤ x.weight ∧ x.response ≤ 1 ∧
      allowed k gap x.receiver ∧ allowed k gap x.donor ∧
      (high < x.receiver + x.donor → x.response ≤ tail)) :
    signal xs ≤ atFloor k xs + tail * mass xs := by
  induction xs with
  | nil => simp [signal, atFloor, mass] <;> grind
  | cons x xs ih =>
    have step := ih (fun y hy => good y (List.mem_cons_of_mem _ hy))
    obtain ⟨hw, hr, hp, hq, outside⟩ := good x (by simp)
    unfold allowed at hp hq
    have expansion : tail * (x.weight + mass xs) =
        x.weight * tail + tail * mass xs := by grind
    have add : signal (x :: xs) = x.weight * x.response + signal xs := by
      simp [signal]
    have total : mass (x :: xs) = x.weight + mass xs := by simp [mass]
    rw [add, total, expansion]
    by_cases h : x.receiver = k ∧ x.donor = k
    · have eq : atFloor k (x :: xs) = x.weight + atFloor k xs := by
        simp [atFloor, h]
      have := mul_le_mul_of_nonneg_left hr hw
      have := mul_nonneg hw ht
      rw [eq]
      grind
    · have eq : atFloor k (x :: xs) = atFloor k xs := by simp [atFloor, h] <;> grind
      have := mul_le_mul_of_nonneg_left (outside (by grind)) hw
      rw [eq]
      grind

/-- A measured excess over the two allowances forces both floor components
in the same joint bank, regardless of the other occupied frequencies. -/
theorem resolve (xs : List (Line F)) (k gap tail rate error : F)
    (total : mass xs = 1) (sample : rate ≤ signal xs + error)
    (detected : tail + error < rate) (ht : 0 ≤ tail)
    (floor : 1000*k ≥ 3418) (upper : 1000*k ≤ 3419) (next : 233*gap ≥ 800)
    (good : ∀ x ∈ xs, 0 ≤ x.weight ∧ x.response ≤ 1 ∧
      allowed k gap x.receiver ∧ allowed k gap x.donor ∧
      (68474 < 10000*(x.receiver + x.donor) → x.response ≤ tail))
    (high : F) (edge : 10000*high = 68474) :
    0 < atFloor k xs ∧ rate ≤ atFloor k xs + tail + error := by
  have bound := leakage xs k gap high tail (by grind) (by grind) ht (by
    intro x hx
    obtain ⟨a, b, c, d, e⟩ := good x hx
    exact ⟨a, b, c, d, fun h => e (by grind)⟩)
  rw [total] at bound
  grind

omit [LE F] [LT F] [Std.IsLinearOrder F] [Std.LawfulOrderLT F] [OrderedRing F] in
/-- B starts at load 2 and H at 22. A returns to load 2. -/
theorem average (k b h fee : F) (hb : b = (k + 3*fee) - 2*fee)
    (hh : h = (k + 21*fee) - 22*fee) :
    b + h = 2*k ∧ b - h = 2*fee := by grind

end ReciprocalSeam.WeakSettlement
