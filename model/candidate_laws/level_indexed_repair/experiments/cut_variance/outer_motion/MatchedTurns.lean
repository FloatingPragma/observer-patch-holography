import Std

namespace OPH.OuterMotion

/-- Before issuing the sole freely moving excess, its payer holds two
units. The opening reserve, total local grants and initial cyclic door are
the same on both preparations at an exterior payer (the launcher may have
one common grant). The two balance equations count that payer's receipts
and issues, including its earlier source history. Readiness advances one
door per issue. Thus matching the local receipt date modulo three already
fixes the outgoing door for this instrument. -/
theorem turn_iff_credit_eq_mod_three
    (opening grants hand receivedA paidA receivedB paidB : Nat)
    (left : opening + grants + receivedA = 2 + paidA)
    (right : opening + grants + receivedB = 2 + paidB) :
    (hand + paidA) % 3 = (hand + paidB) % 3 ↔
      receivedA % 3 = receivedB % 3 := by omega

end OPH.OuterMotion
