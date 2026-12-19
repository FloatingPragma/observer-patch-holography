# Can an observer predict a charged hand without knowing the free turns?

Use Unison Spindle and the matched Loom control. The final law
has not been found. The data are local signs and the settings
needed to predict them. Each settlement supplies a complete copy
to receivers 0 and 319. Count each answer once.

[Design](DESIGN.md) · [Fit](calibrate.py) · [Learned phases](learned.json)
· [Collider runs](fresh.py) · [Predictions](predict.py)

## 2a · A clock built from the readings

Take the 146 [calibration settlements](README.md#which-readings-are-shared)
through label 48 or settlement. Use exchanged hands ending at
unit load. This selection can include outgoing cancellation events.
Keep the recorded openings, transfer rule, port action, preparation
and binary analyser calibration. Withhold both free clock angles.
Use no physical time conversion or known particle mass.

For a hand one label past reset, multiply the three port pulses and
recorded transfers in the order of its path. This gives three complex
amplitudes \(a,b,c\). With \(z=e^{-ix}\) and \(w=e^{-iy}\)
for the two unknown rotations the plus probability is

\[
 |a+bz+cw|^2
 =|a|^2+|b|^2+|c|^2+
 2\Re(\bar a b z+\bar a c w+\bar c b z\bar w).
\]

Subtract the first three terms from the plus indicator. Regress on
the six real columns of this expression, treating the coefficients
of \(z,w,z\bar w\) independently. This [design](calibrate.py) has
rank six and condition number 4.27 on 49,639 signs per law.
For coefficient \(j\) in the unweighted fit the squared norm of
its weights is \([(X^\top X)^{-1}]_{jj}\). Under the independent
binary calibration, multiply its square root by
\(\sqrt{\log(12/0.001)/2}\) for a simultaneous Hoeffding half-width
over all six coordinates. Enclose each rectangle in a disk. When
the disk misses zero its tangent rays give the angular bounds.
Take angles modulo \(2\pi\).

Test each fitted pair in two ways. Use its angles directly.
Also use it to start a local likelihood fit to all 169,040
unit-load arrivals through label 48. This second fit assumes
constant phases across different reset ages. The two fits make
different predictions. Both remain frozen during validation.

## Tests on a different set of charged arrivals

Use L2 seeds 426093 through 473093 by thousands. The standalone
Collider runs both laws, writes the active histories and local
seals, and checks a second replay of each law. Compare both
deliveries and the entire repair and field records across laws.
Read the charged answers only after constructing their paths.
Use each exchanged arrival with a vacancy or double through label
48 or settlement.

For a reset age \(k\), the forecast is the squared modulus of
the measured triplet polynomial evaluated at \(z\) plus the
doublet coefficient times \(w^k\), with the sum taken before
squaring. Use probabilities clipped to
\([10^{-12},1-10^{-12}]\). Compare log likelihoods on exactly
the same answers. A log advantage above \(\log 1000\) rejects
a specified rival at risk 0.001 by the likelihood ratio bound.
The waiting-time rival replaces \(k\) in the doublet alone with
the time since the receiving home's own reset, in local labels.

A separate test can reject the learned forecast itself. Give
the 24 nearby fixed settings in the [design](DESIGN.md) equal
weight. Compare the mixture of their **joint** likelihoods to
the learned forecast. The cutoff is the same. Each comparison
has its own risk. Several use the same signs.

For the separate low-angle test leave the doublet phase free
per sign. Use the learned forecast in the numerator of the
[interval test](SEALS.md#why-the-likelihood-test-covers-all-owners-phases).
At the active detector the two triplet components add coherently.
The alternatives require the measured pulse and transfer calibration.
