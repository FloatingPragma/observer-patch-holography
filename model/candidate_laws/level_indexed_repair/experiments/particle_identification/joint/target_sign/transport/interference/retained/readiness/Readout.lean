import Mathlib.Tactic

/-! One resident and `w` payable units start at the target, on the receiver-facing
door. Its measured stock coefficient and initial door offset are both one mod 3.
Each target issue rotates the door once and pays a neighbour with coefficient zero.
After the w issues, a standard unit probe funds one further issue per slot. -/
namespace RetainedEmitter

def initialSign (w : ℕ) : ℕ := (w + 2) % 3

/-- On the measured zero-weight outlets, every issue removes one stock unit
    and advances the three-position door. Their sum modulo three survives. -/
theorem sign_during_drain (w issued : ℕ) (affordable : issued ≤ w) :
    (w - issued + 1 + (1 + issued) % 3) % 3 = initialSign w := by
  unfold initialSign
  omega

def reachesReceiver (w : ℕ) (slot : Fin 3) : Prop :=
  (w + slot.val) % 3 = 0

/-- From its own pulse position (slots indexed 0,1,2) the receiver reads the
    initial ternary sign. The three slots translate to residues 2,1,0. -/
theorem pulse_iff_sign (w : ℕ) (slot : Fin 3) :
    reachesReceiver w slot ↔ initialSign w = 2 - slot.val := by
  unfold reachesReceiver initialSign
  have bound := slot.isLt
  omega

/-- Of w consecutive issues starting at O, (w+2)/3 land at O. Its pre-frame
    count and the subsequent pulse determine the initial work without an upper bound. -/
theorem recover_paid_work (w : ℕ) (slot : Fin 3) (hit : reachesReceiver w slot) :
    w + slot.val = 3 * ((w + 2) / 3) := by
  unfold reachesReceiver at hit
  have bound := slot.isLt
  omega

theorem one_pulse (w : ℕ) : ∃! slot : Fin 3, reachesReceiver w slot := by
  refine ⟨⟨2 - initialSign w, by unfold initialSign; omega⟩, ?_, ?_⟩
  · apply (pulse_iff_sign ..).2
    unfold initialSign
    simp
    omega
  · intro slot h
    apply Fin.ext
    have e := (pulse_iff_sign w slot).1 h
    have bound := slot.isLt
    simp
    omega

/-- A hidden whole turn of work, or another full three-slot inquiry, preserves the readout. -/
theorem whole_turns (w k : ℕ) (slot : Fin 3) :
    reachesReceiver (w + 3*k) slot ↔ reachesReceiver w slot := by
  unfold reachesReceiver
  omega

end RetainedEmitter
