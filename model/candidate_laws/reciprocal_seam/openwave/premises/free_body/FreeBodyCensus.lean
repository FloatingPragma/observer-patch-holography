/-
Finite statements behind the free-body census on Reciprocal Seam. Check from the RER root with

  (cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/premises/free_body/FreeBodyCensus.lean)

Labels: 0 vacancy, 1-3 colours, 4 weak upper, 5 weak lower, 6 double (SPEC.md, electric.py).
(1) The coarse guard never admits a load-one label, so every guarded primary service leaves a
    load-one label exactly where it is, under any order and any repetition of services.
(2) The modelled guarded service and every booked full exchange preserve the colour and weak totals
    of the two stocks (checked on all 49 ordered label pairs).
(3) A per-constituent energy offset leaves every comparison of equal constituent totals unchanged
    and shifts the others by the offset times the constituent change.
(4) On one positive mass shell a kinetic increment selects the offset: two rest energies that differ
    by a common offset satisfy the shell together at one nonzero increment and momentum only if the
    offset is zero.
-/
import Mathlib.Tactic

namespace ReciprocalSeam.FreeBodyCensus

/-- Load of a stock label. -/
def load : Nat → Nat
  | 0 => 0
  | 1 => 1
  | 2 => 1
  | 3 => 1
  | 4 => 1
  | 5 => 1
  | _ => 2

/-- Colour and weak constituent counts of a stock label. -/
def nC : Nat → Nat
  | 1 => 1
  | 2 => 1
  | 3 => 1
  | _ => 0

def nW : Nat → Nat
  | 4 => 1
  | 5 => 1
  | 6 => 2
  | _ => 0

/-- The coarse guard: absolute load contrast two. -/
def ready (x y : Nat) : Bool := (load x == 2 && load y == 0) || (load x == 0 && load y == 2)

/-- A completed guarded primary service on sharp labels. The registered strict write has the two
coin terms `(4, 5)` and `(5, 4)`; this model keeps the sharp term `(4, 5)`, and every statement
below about a load-one site holds for either term. The quiet branch restores the staged stocks. -/
def serve (x y : Nat) : Nat × Nat := if ready x y then (4, 5) else (x, y)

/-- A booked full exchange. -/
def exchange (x y : Nat) : Nat × Nat := (y, x)

theorem ready_left (x y : Nat) (hx : load x = 1) : ready x y = false := by
  simp [ready, hx]

theorem ready_right (x y : Nat) (hy : load y = 1) : ready x y = false := by
  simp [ready, hy]

theorem serve_single_left (x y : Nat) (hx : load x = 1) : serve x y = (x, y) := by
  simp [serve, ready_left x y hx]

theorem serve_single_right (x y : Nat) (hy : load y = 1) : serve x y = (x, y) := by
  simp [serve, ready_right x y hy]

/-- One service on the contact `e` of a word `w : site → label`. -/
def step (w : Nat → Nat) (e : Nat × Nat) : Nat → Nat := fun k =>
  if k = e.1 then (serve (w e.1) (w e.2)).1
  else if k = e.2 then (serve (w e.1) (w e.2)).2 else w k

theorem step_keeps_single (w : Nat → Nat) (e : Nat × Nat) (s : Nat) (hs : load (w s) = 1) :
    step w e s = w s := by
  unfold step
  by_cases h1 : s = e.1
  · subst h1; simp [serve_single_left _ _ hs]
  · by_cases h2 : s = e.2
    · subst h2; simp [h1, serve_single_right _ _ hs]
    · simp [h1, h2]

/-- (1) Under any finite sequence of guarded primary services, in any order and with any
repetition, a site holding a load-one label keeps that exact label. -/
theorem services_keep_single (cs : List (Nat × Nat)) (w : Nat → Nat) (s : Nat)
    (hs : load (w s) = 1) : (cs.foldl step w) s = w s := by
  induction cs generalizing w with
  | nil => rfl
  | cons e t ih =>
    simp only [List.foldl]
    have h := step_keeps_single w e s hs
    rw [ih (step w e) (by rw [h]; exact hs), h]

/-- (2) The modelled guarded service preserves colour and weak totals on all 49 ordered label pairs. -/
theorem serve_conserves :
    ∀ x, x < 7 → ∀ y, y < 7 →
      nC (serve x y).1 + nC (serve x y).2 = nC x + nC y ∧
      nW (serve x y).1 + nW (serve x y).2 = nW x + nW y := by
  decide

theorem exchange_conserves (x y : Nat) :
    nC (exchange x y).1 + nC (exchange x y).2 = nC x + nC y ∧
    nW (exchange x y).1 + nW (exchange x y).2 = nW x + nW y := by
  simp [exchange, Nat.add_comm]

/-- The exchange moves every label whose peer holds a different label. -/
theorem exchange_moves (x y : Nat) (hxy : x ≠ y) : (exchange x y).1 ≠ x ∧ (exchange x y).2 = x := by
  simp [exchange, Ne.symm hxy]

/-- (3) A per-constituent offset cancels from every comparison of equal constituent totals. -/
theorem offset_invariant (eI eF lc lw : ℝ) (cI cF wI wF : ℝ) (hc : cI = cF) (hw : wI = wF) :
    (eF + lc * cF + lw * wF) - (eI + lc * cI + lw * wI) = eF - eI := by
  subst hc; subst hw; ring

/-- The same offset shifts a comparison across constituent sectors by `lc ΔC + lw ΔW`. -/
theorem offset_shift (eI eF lc lw cI cF wI wF : ℝ) :
    (eF + lc * cF + lw * wF) - (eI + lc * cI + lw * wI) = (eF - eI) + lc * (cF - cI) + lw * (wF - wI) := by
  ring

/-- (4) A kinetic increment `de` and momentum reading `cp` of one excitation are offset-invariant.
If the shell holds for a rest energy `e0` and also for `e0 + l` at the same nonzero increment, the
offset vanishes: the shell premise on a free branch selects the zero of energy. -/
theorem shell_selects_offset (e0 l de cp : ℝ) (hd : de ≠ 0)
    (h0 : (e0 + de) ^ 2 = e0 ^ 2 + cp ^ 2) (hl : (e0 + l + de) ^ 2 = (e0 + l) ^ 2 + cp ^ 2) :
    l = 0 := by
  have h : 2 * l * de = 0 := by nlinarith [h0, hl]
  rcases mul_eq_zero.mp h with h' | h'
  · linarith
  · exact absurd h' hd

end ReciprocalSeam.FreeBodyCensus

#print axioms ReciprocalSeam.FreeBodyCensus.services_keep_single
#print axioms ReciprocalSeam.FreeBodyCensus.serve_conserves
#print axioms ReciprocalSeam.FreeBodyCensus.exchange_conserves
#print axioms ReciprocalSeam.FreeBodyCensus.offset_invariant
#print axioms ReciprocalSeam.FreeBodyCensus.offset_shift
#print axioms ReciprocalSeam.FreeBodyCensus.shell_selects_offset
