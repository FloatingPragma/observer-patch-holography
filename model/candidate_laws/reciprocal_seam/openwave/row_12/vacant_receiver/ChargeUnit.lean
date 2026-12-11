import Std

namespace ReciprocalSeam.VacantReceiver

/-- Two conserved counts permit a family of conserved linear combinations.
The termwise colour-custody check on the native instruments supplies hc. -/
theorem conservedFamily (a b a' b' c d c' d' k : Int)
    (hq : a + b = a' + b') (hc : c + d = c' + d') :
    (a+k*c) + (b+k*d) = (a'+k*c') + (b'+k*d') := by
  have h := congrArg (fun n : Int => k*n) hc
  simp only [Int.mul_add] at h
  omega

/-- At an independently neutral packet of three equivalent colours, an upper
weak stock of charge zero and a lower of charge -e, neutrality would fix q. -/
theorem neutralPacket (q e : Int) (neutral : q + q + q + 0 - e = 0) : 3*q = e := by omega

/-- A sharp unit or any mixture sampled on its integer support cannot supply
one raw electrode step when the calibrated whole unit takes three. -/
theorem sharpFraction : ¬ ∃ n : Int, 3*n = 1 := by omega

end ReciprocalSeam.VacantReceiver
