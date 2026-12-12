# Can the calibration distinguish extra noise from a larger action phase?

The first pass reproduced the six crossings but a common increase in
covariance by 25% passed the two-wait test. It changed the predicted angle
scale by the same factor. Two further checks were designed with that
failure and the existing receiver records known.

1. Restore just **one** response phase, using the smallest two addresses
   with a common first return (1 and 10), at the first nontrivial delay,
   with 25 unchanged. A conditional phase difference rejects single-word
   energy offsets. Under uniform Gaussian excess noise of factor at least
   one, infer the phase per hop from this response. Check every other
   direction and delay. Keep the noisy preparation while predicting its
   loss. Do not treat this as blind confirmation.
2. Cut the number of commissioned settings by taking the strongest
   unresolved diagonal, reading only its unseen cross terms, and repeating
   until the residual is below the rounding threshold. Check against
   every unused setting. Separately recover h and the action conversion
   only if the signed incidence, area and charge standards are supplied.
   Treat these as calibrations on the declared law.
