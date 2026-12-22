import Mathlib.Tactic

namespace OPH.MamenasVisser.SocketBudget

structure Reading where
  tag : ℕ
  socketA : ℕ
  socketB : ℕ

def quanta (r : Reading) : ℕ := r.tag + r.socketA + r.socketB

/-- Count the middle tag as one calibrated gap and the low tag as zero.
A declared conserving visit can change one socket and the tag. A refusal
holds the last occupied registers and closes the subsequent visits. -/
inductive Reach : Reading → Reading → Prop
  | first (r) : Reach r r
  | another {x y z} (before : Reach x y) (booking : quanta z = quanta y) :
      Reach x z

theorem reachable_quanta {a b : Reading} (trace : Reach a b) :
    quanta b = quanta a := by
  induction trace with
  | first => rfl
  | another _ booking ih => exact booking.trans ih

/-- An eligible middle launch cannot yield two positive outlet counts at any
finite appointment. Each receiver count is bounded by its own socket. -/
theorem middle_excludes_joint {endRecord : Reading} {receivedA receivedB : ℕ}
    (trace : Reach ⟨1, 0, 0⟩ endRecord)
    (guideA : receivedA ≤ endRecord.socketA)
    (guideB : receivedB ≤ endRecord.socketB) :
    ¬ (0 < receivedA ∧ 0 < receivedB) := by
  have budget := reachable_quanta trace
  simp [quanta] at budget
  omega

/-- The terminal energy budget applies also when the two separately observed
positive lines vary within their respective calibration intervals. -/
theorem minimum_lines_exclude_pair (source lowA lowB measuredA measuredB residue : ℝ)
    (budget : measuredA + measuredB + residue = source)
    (a : lowA ≤ measuredA) (b : lowB ≤ measuredB)
    (remaining : 0 ≤ residue) (short : source < lowA + lowB) : False := by
  linarith

end OPH.MamenasVisser.SocketBudget
