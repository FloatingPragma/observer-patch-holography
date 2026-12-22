import Lean

namespace OPH.MamenasVisser.GatewayImpulse

/-- Signed representative of the cyclic five-bin pointer. -/
def signedBin (k : Int) : Int := (k + 2) % 5 - 2

/-- On the guarded chart the reciprocal Fourier shift preserves the ordinary integer sum. -/
theorem guarded_impulse (k a : Int)
    (binLow : -1 ≤ k) (binHigh : k ≤ 1) (kickLow : -1 ≤ a) (kickHigh : a ≤ 1) :
    signedBin (k + a) + signedBin (-a) = k := by
  unfold signedBin
  omega

/-- An unguarded boundary bin gives a cyclic sum with a different integer representative. -/
theorem boundary_wrap : signedBin (2 + 1) + signedBin (-1) = -3 := by decide

end OPH.MamenasVisser.GatewayImpulse
