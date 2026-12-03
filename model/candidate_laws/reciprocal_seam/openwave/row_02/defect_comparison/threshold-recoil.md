# Can two outgoing stocks split an independently weighed neutral threshold?

An absolute neutral threshold fixes the *sum* of the two rest energies once the interaction and binding terms are accounted for. We tested whether any set of such threshold readings could also determine the energy of the negatively charged stock. We found two assignments that reproduce every neutral product energy, all 102 nonzero branches of the 49 native writes, and all nine held-out storage readings, yet give the negative endpoint different energies. [Inputs and results](threshold-recoil.json)

| Assigned energy in apparatus gaps | First assignment | Second assignment |
| --- | ---: | ---: |
| Charged weak endpoint | 1 | ½ |
| Upper weak stock with the three-colour reference | 1 | 1½ |
| Sum above vacuum | 2 | 2 |
| Neutral double and three-colour source above vacuum | 3 | 3 |
| Work from this source on formation | 1 | 1 |

The second assignment adds half a gap per unit of signed electric charge to every stock energy. The shift cancels on every neutral composition and on every charge-balanced transition when the compensator is included. We allowed arbitrary additive, vacuum-subtracted energies for the six nonvacant basis stocks. Even granting the exact thresholds of all 24 distinct nonempty neutral basis compositions of up to four stocks, the resulting matrix has rank five. Its sole undetermined direction is electric charge. Allowing still larger neutral compositions preserves that direction. With a less complete physical menu, more directions may remain. These are competing assignments to rest energies on this static record menu. Imposing an independently proved equality between the two rest masses would distinguish them immediately. [Exact rank and native column replay](threshold_recoil.py) · [Existing Level 202 neutral comparator](../NEUTRAL_PAIR_THRESHOLD.md)

## An experiment that distinguishes the assignments

1. Weigh the complete neutral source relative to the vacuum in a common rest frame. Measure the work released to storage and the final field, binding and reference contributions. From these independent readings obtain the sum \(T=E_-+E_+\) of the separated rest energies.
2. Give initially resting, tagged carriers equal and opposite impulses at the same calibrated source, or use a closed two-body release at rest. Bound any recoil of the support, emitted radiation and unseen outputs. Each carrier must have a freely recoiling branch on which its rest energy stays fixed. Verify the tags on arrival. Measure the energy \(a\) released when the negative carrier is brought to rest and the corresponding energy \(b\) for the positive carrier. Account for all other energy exchange in each stopping operation.
3. Fit \(E_-\) from the first kinetic partition. Vary the release energy and predict a second partition using the same \(E_-\) and \(T\). Restore the release apparatus to its blank setting and verify energy closure. Repeat with the receiving detectors exchanged as a calibration control.

The mass-shell theorem gives \(2E_-a+a^2=(cp_-)^2\) and \(2E_+b+b^2=(cp_+)^2\). Equal and opposite momenta remove the common momentum scale. For \(a+b>0\), the finite inversion is

\[
 E_-=\frac{2Tb+b^2-a^2}{2(a+b)} .
\]

A bounded difference \(r=(cp_-)^2-(cp_+)^2\) adds \(r/[2(a+b)]\) to the estimate. Thus a measured bound on recoil imbalance translates directly into a mass error. Common nonzero impulses, a known equal-mass reference and swapping the two stopping meters provide controls independent of the assumed mass assignment. [Mass-shell theorem](../../../../../../Lean/Geometry/MassShellKinematics.lean#L70) · [Machine-checked two-body inverse](threshold_recoil.lean)

| Total kinetic energy supplied | Negative and positive stopping energies if \(E_-=1\) | Negative and positive stopping energies if \(E_-=1/2\) |
| --- | --- | --- |
| 1 gap | ½, ½ | ⅔, ⅓ |
| 2 gaps, held out | 1, 1 | 5/4, 3/4 |

These are finite instrument controls. With simultaneous absolute errors of 0.01 gap on each of \(T,a,b\), and 0.01 gap squared on \(r\), the first drive gives disjoint intervals for \(E_-\), approximately \([0.9600,1.0403]\) and \([0.4616,0.5386]\) gaps. The exact enclosures allow arbitrary correlations among these errors. [Control predictions and exact intervals](threshold-recoil.json)

On the two archived Level 202 formations the positive comparator is an upper weak stock with an added three-colour reference. Observers have yet to identify a freely recoiling positive carrier or a vacuum-referenced value of \(T\) on either formation. The four subsequent native contacts recorded zero delivery of a signed marker to the adjacent receiver. An added swap delivered the mark to that receiver. Those measurements test marker transport. The stopping energies and closed two-body release required here remain open on this native readout. [Matched native contacts and transfer control](../recoil.json)

The same test can start on a small complete sphere where all sources, supports and sink records are visible. A transfer to either large catalogue member requires the same observed preparation, freely moving carriers, rest reference and calorimetry on its certified domain. A paired recoil is also applicable to a positive carrier of different rest mass. The source balance must then include its actual binding and excitation energies.

From the reverse-engineering-reality checkout, run the Python verification. From its Lean directory, run the proof check.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.defect_comparison.threshold_recoil --verify
lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_02/defect_comparison/threshold_recoil.lean
~~~
