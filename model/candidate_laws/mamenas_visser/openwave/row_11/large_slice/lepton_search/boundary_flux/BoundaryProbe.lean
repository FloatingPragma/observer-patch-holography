import Mathlib.Algebra.Group.Defs

namespace OPH.MamenasVisser.BoundaryProbe

/-- Equal controls before and after the same booked local turn leave no
    counting-field phase when the turn preserves the calibrated load. -/
theorem phase_echo {R : Type*} [Monoid R] (phase turn inverse : R)
    (commutes : phase * turn = turn * phase)
    (cancels : phase * inverse = 1) :
    phase * turn * inverse = turn := by
  rw [commutes, mul_assoc, cancels, mul_one]

/-- Recoding a boundary comparison cannot distinguish two preparations with
    the same comparison records and the same independent readout inputs. -/
theorem equal_decoded_records {Bank Reference Reading : Type*}
    (read : Bank → Reference → Reading) {forward reverse : Bank}
    (sameBank : forward = reverse) (reference : Reference) :
    read forward reference = read reverse reference :=
  congrArg (fun bank => read bank reference) sameBank

end OPH.MamenasVisser.BoundaryProbe
