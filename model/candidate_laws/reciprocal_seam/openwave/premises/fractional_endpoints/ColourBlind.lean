-- Check from the RER root:
--   (cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/premises/fractional_endpoints/ColourBlind.lean)
-- The final `#eval` prints the transcribed term table; kernel_table.mjs compares it with the Collider's WASM kernel.
import Mathlib

/-!
# The registered seam comparisons write charge, not colour

Transcription of `term` in `src/electric.rs` of the Large Defect Collider, the kernel of the Reciprocal Seam electric
seams (the same table as `repair_terms` and `swap_term` in `model/candidate_laws/reciprocal_seam/electric.py`).
Labels: 0 vacancy, 1 2 3 colour, 4 upper weak, 5 lower weak, 6 double. Charges in thirds of e.

1. `term_class_all`: every term of every registered seam comparison (primary repair, booked full exchange, withheld
   exchange) depends on its two input labels only through their charge classes (the three colour labels form one
   class), including amplitude, coin, collar and flux change. No term writes a colour label that was not an input
   label (`no_colour_written`); only the booked full exchange brings a colour level to an endpoint that held none
   (`colour_moves_only_by_exchange`, `colour_moves_only_by_exchange_right`); the primary repair keeps each endpoint's
   charge modulo three (`repair_residue`, the hypothesis of `ReciprocalSeam.Fragmentation.region_residue`).
2. `run_class`: on any set of owners and for any program of registered seam comparisons with chosen branches, two
   configurations with the same charge classes keep the same classes and write the same seam-flux record. Applied to
   prefixes, the records agree after every step. A reader of seam flux alone therefore sees charge and no colour.
3. Labels in the committed normalization of `Lean/Screen/GlobalFormCharacterDescent.lean` (q = 6Y, triality t,
   weak duality d): the single colour level of the law's dual code satisfies 2t + 3d + q = 0 mod 6, a colour
   singlet with the same fractional hypercharge does not, and on descending labels q and d fix t. Descent classifies
   representation labels; it selects no physical global form.
-/

namespace ReciprocalSeam.ColourBlind

/-- `CHARGE_THIRDS` of the registered law. -/
def q : Fin 7 → ℤ := ![0, 1, 1, 1, 0, -3, -3]

/-- Charge class: the three colour labels form one class. -/
def cls : Fin 7 → Fin 5 := ![0, 1, 1, 1, 2, 3, 4]

inductive Op | repair | exchange | withhold
  deriving DecidableEq, Fintype

structure Term where
  left : Fin 7
  right : Fin 7
  amp : ℤ
  coin : Option (Fin 2)
  collar : Option ℤ
  change : ℤ
  deriving DecidableEq

def strictInput (l r : Fin 7) : Bool := (l == 6 && r == 0) || (l == 0 && r == 6)

def count (op : Op) (l r : Fin 7) : ℕ :=
  if op = Op.repair ∧ strictInput l r = true then 4 else 1

/-- `term` of `src/electric.rs`: the strict repair has four terms, (upper, lower) with amplitude +1/2 and
(lower, upper) with -1/2 for each coin; the exchange swaps the labels; every other comparison is the identity.
`amp` is in halves. `change` is the outward flux change at the left endpoint,
`CHARGE_THIRDS[next_left] - CHARGE_THIRDS[left]`. -/
def term (op : Op) (l r : Fin 7) (br : Fin 4) : Option Term :=
  if br.val < count op l r then
    if count op l r = 4 then
      let a : Fin 7 := if br.val % 2 = 0 then 4 else 5
      let b : Fin 7 := if br.val % 2 = 0 then 5 else 4
      let amp : ℤ := if br.val % 2 = 0 then 1 else -1
      some ⟨a, b, amp, some ⟨br.val / 2, by have := br.isLt; omega⟩, some (if l = 6 then 2 else -2), q a - q l⟩
    else match op with
      | Op.exchange => some ⟨r, l, 2, none, none, q r - q l⟩
      | _ => some ⟨l, r, 2, none, none, 0⟩
  else none

/-- What a term shows of the stocks: charge classes, amplitude, coin, collar and flux change. -/
structure View where
  cl : Fin 5
  cr : Fin 5
  amp : ℤ
  coin : Option (Fin 2)
  collar : Option ℤ
  change : ℤ
  deriving DecidableEq

def view (t : Term) : View := ⟨cls t.left, cls t.right, t.amp, t.coin, t.collar, t.change⟩

/-- The class map loses only the colour index. -/
theorem cls_fibres : ∀ x y : Fin 7, cls x = cls y → x = y ∨ (q x = 1 ∧ q y = 1) := by decide

def ops : List Op := [Op.repair, Op.exchange, Op.withhold]

theorem ops_complete : ∀ op : Op, op ∈ ops := by intro op; cases op <;> simp [ops]

/-- Every registered term depends on its inputs only through their charge classes. -/
theorem term_class_all : ∀ op ∈ ops, ∀ (l₁ r₁ l₂ r₂ : Fin 7) (br : Fin 4),
    cls l₁ = cls l₂ → cls r₁ = cls r₂ →
    (term op l₁ r₁ br).map view = (term op l₂ r₂ br).map view := by
  decide

theorem term_class (op : Op) (l₁ r₁ l₂ r₂ : Fin 7) (br : Fin 4)
    (hl : cls l₁ = cls l₂) (hr : cls r₁ = cls r₂) :
    (term op l₁ r₁ br).map view = (term op l₂ r₂ br).map view :=
  term_class_all op (ops_complete op) l₁ r₁ l₂ r₂ br hl hr

/-- The flux change is the calibrated charge entering the left endpoint, and the charge is conserved. -/
theorem change_is_charge : ∀ op ∈ ops, ∀ (l r : Fin 7) (br : Fin 4),
    (term op l r br).all (fun t => decide (t.change = q t.left - q l ∧ q t.left + q t.right = q l + q r)) := by
  decide

/-- No registered term writes a colour label that was not an input label. -/
theorem no_colour_written : ∀ op ∈ ops, ∀ (l r : Fin 7) (br : Fin 4),
    (term op l r br).all (fun t => decide ((q t.left = 1 → t.left = l ∨ t.left = r) ∧
      (q t.right = 1 → t.right = l ∨ t.right = r))) := by
  decide

/-- The primary repair keeps each endpoint's charge modulo three (the hypothesis of `region_residue`). -/
theorem repair_residue : ∀ (l r : Fin 7) (br : Fin 4),
    (term Op.repair l r br).all (fun t => decide ((q t.left - q l) % 3 = 0 ∧ (q t.right - q r) % 3 = 0)) := by
  decide

/-- Only the booked full exchange brings a colour level to a left endpoint that held none. -/
theorem colour_moves_only_by_exchange : ∀ op ∈ ops, ∀ (l r : Fin 7) (br : Fin 4),
    (term op l r br).all (fun t => decide ((q t.left = 1 ∧ q l ≠ 1) → op = Op.exchange)) := by
  decide

/-- Only the booked full exchange brings a colour level to a right endpoint that held none. -/
theorem colour_moves_only_by_exchange_right : ∀ op ∈ ops, ∀ (l r : Fin 7) (br : Fin 4),
    (term op l r br).all (fun t => decide ((q t.right = 1 ∧ q r ≠ 1) → op = Op.exchange)) := by
  decide

/-- The booked full exchange does move a colour level across a seam, with flux change -1 at the left endpoint. -/
theorem exchange_moves_colour :
    (term Op.exchange 1 4 0).map (fun t => (t.left, t.right, t.change)) = some (4, 1, -1) := by
  decide

section Program
variable {V : Type*} [DecidableEq V]

/-- One seam comparison: owners `u ≠ v`, an operation and a branch. -/
structure Step (V : Type*) where
  u : V
  v : V
  op : Op
  br : Fin 4

/-- Oriented seam-flux record: `E u v` is the reading of `u` facing `v`. -/
def apply (s : Step V) (cfg : V → Fin 7) (E : V → V → ℤ) : Option ((V → Fin 7) × (V → V → ℤ)) :=
  (term s.op (cfg s.u) (cfg s.v) s.br).map fun t =>
    (Function.update (Function.update cfg s.u t.left) s.v t.right,
     fun a b => if a = s.u ∧ b = s.v then E a b + t.change
       else if a = s.v ∧ b = s.u then E a b - t.change else E a b)

def run : List (Step V) → (V → Fin 7) → (V → V → ℤ) → Option ((V → Fin 7) × (V → V → ℤ))
  | [], cfg, E => some (cfg, E)
  | s :: rest, cfg, E => (apply s cfg E).bind fun p => run rest p.1 p.2

/-- Two outcomes agree in charge classes and in the seam-flux record. -/
def Matched (x y : Option ((V → Fin 7) × (V → V → ℤ))) : Prop :=
  match x, y with
  | none, none => True
  | some (c₁, E₁), some (c₂, E₂) => (∀ w, cls (c₁ w) = cls (c₂ w)) ∧ E₁ = E₂
  | _, _ => False

theorem apply_class (s : Step V) (huv : s.u ≠ s.v) (c₁ c₂ : V → Fin 7) (E : V → V → ℤ)
    (h : ∀ w, cls (c₁ w) = cls (c₂ w)) : Matched (apply s c₁ E) (apply s c₂ E) := by
  have key := term_class s.op (c₁ s.u) (c₁ s.v) (c₂ s.u) (c₂ s.v) s.br (h s.u) (h s.v)
  unfold apply
  cases h₁ : term s.op (c₁ s.u) (c₁ s.v) s.br with
  | none =>
    cases h₂ : term s.op (c₂ s.u) (c₂ s.v) s.br with
    | none => simp [Matched]
    | some t₂ => rw [h₁, h₂] at key; simp at key
  | some t₁ =>
    cases h₂ : term s.op (c₂ s.u) (c₂ s.v) s.br with
    | none => rw [h₁, h₂] at key; simp at key
    | some t₂ =>
      rw [h₁, h₂] at key
      simp only [Option.map_some, Option.some.injEq, view, View.mk.injEq] at key
      obtain ⟨hl, hr, -, -, -, hc⟩ := key
      simp only [Option.map_some, Matched]
      refine ⟨fun w => ?_, ?_⟩
      · by_cases hv : w = s.v
        · subst hv; simp [hr]
        · by_cases hu : w = s.u
          · subst hu; simp [Function.update_of_ne huv, hl]
          · simp [Function.update_of_ne hv, Function.update_of_ne hu, h w]
      · funext a b; simp [hc]

/-- **Colour-blind field record.** Any program of registered seam comparisons writes the same seam flux for every
colour assignment with the same charge classes. -/
theorem run_class (prog : List (Step V)) (hprog : ∀ s ∈ prog, s.u ≠ s.v) :
    ∀ (c₁ c₂ : V → Fin 7) (E : V → V → ℤ), (∀ w, cls (c₁ w) = cls (c₂ w)) →
      Matched (run prog c₁ E) (run prog c₂ E) := by
  induction prog with
  | nil => intro c₁ c₂ E h; exact ⟨h, rfl⟩
  | cons s rest ih =>
    intro c₁ c₂ E h
    have hs := apply_class s (hprog s (by simp)) c₁ c₂ E h
    have hrest : ∀ s ∈ rest, s.u ≠ s.v := fun s hs => hprog s (by simp [hs])
    simp only [run]
    cases h₁ : apply s c₁ E with
    | none =>
      cases h₂ : apply s c₂ E with
      | none => trivial
      | some p₂ => rw [h₁, h₂] at hs; exact hs.elim
    | some p₁ =>
      cases h₂ : apply s c₂ E with
      | none => rw [h₁, h₂] at hs; exact hs.elim
      | some p₂ =>
        rw [h₁, h₂] at hs
        obtain ⟨c₁', E₁⟩ := p₁
        obtain ⟨c₂', E₂⟩ := p₂
        obtain ⟨hc, hE⟩ := hs
        subst hE
        exact ih hrest c₁' c₂' E₁ hc

end Program

/-! Labels in the committed normalization (q = 6Y, triality t, weak duality d). -/

/-- The committed centre character `2t + 3d + q mod 6` (`GlobalFormCharacterDescent.centerChar`). -/
def centerChar (qY : ZMod 6) (t : ZMod 3) (d : ZMod 2) : ZMod 6 :=
  ((2 * t.val + 3 * d.val + qY.val : ℕ) : ZMod 6)

/-- The single colour level of the law's dual code (Y = +1/3, antitriplet) carries a descending label. -/
theorem single_colour_descends : centerChar 2 2 0 = 0 := by decide

/-- The upper and lower weak levels of the dual code (Y = -1/2, weak doublet) carry descending labels. -/
theorem weak_level_descends : centerChar 3 0 1 = 0 := by decide

/-- A colour singlet carrying the same fractional hypercharge does not descend. -/
theorem fractional_singlet_blocked : centerChar 2 0 0 ≠ 0 := by decide

/-- On descending labels the hypercharge and weak duality fix the triality. -/
theorem triality_locked : ∀ (qY : ZMod 6) (d : ZMod 2) (t t' : ZMod 3),
    centerChar qY t d = 0 → centerChar qY t' d = 0 → t = t' := by decide

end ReciprocalSeam.ColourBlind

#print axioms ReciprocalSeam.ColourBlind.term_class_all
#print axioms ReciprocalSeam.ColourBlind.no_colour_written
#print axioms ReciprocalSeam.ColourBlind.repair_residue
#print axioms ReciprocalSeam.ColourBlind.colour_moves_only_by_exchange
#print axioms ReciprocalSeam.ColourBlind.colour_moves_only_by_exchange_right
#print axioms ReciprocalSeam.ColourBlind.run_class
#print axioms ReciprocalSeam.ColourBlind.single_colour_descends
#print axioms ReciprocalSeam.ColourBlind.fractional_singlet_blocked
#print axioms ReciprocalSeam.ColourBlind.triality_locked

-- The transcribed term table, one entry `op,l,r,branch,left,right,amp,coin,collar,change;` per term.
open ReciprocalSeam.ColourBlind in
#eval Id.run do
  let mut out : String := ""
  for (op, code) in [(Op.repair, 0), (Op.exchange, 1), (Op.withhold, 2)] do
    for l in List.finRange 7 do
      for r in List.finRange 7 do
        for br in List.finRange 4 do
          match term op l r br with
          | none => pure ()
          | some t =>
            let coin := match t.coin with | none => "-1" | some c => toString c.val
            let collar := match t.collar with | none => "n" | some c => toString c
            out := out ++ s!"{code},{l.val},{r.val},{br.val},{t.left.val},{t.right.val},{t.amp},{coin},{collar},{t.change};"
  return out
