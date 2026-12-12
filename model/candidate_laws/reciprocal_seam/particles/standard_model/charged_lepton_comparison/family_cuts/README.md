# Which part of the preparation carries the line?

At Level 202 junction **1569391614** a seven-position comparison resolves three charged lines. In **24 of the 108 settings**, observers can change the lowest reading into the highest with certainty by acting only on a neutral part. The same charged part can accompany both readings. The other 84 settings fail this particular factorization test. All 108 give the same relative spacing of one half. [Enrolments and preparation](../independent_energy/SEVEN.md) · [Detector and pulses](compare.py) · [Exact results](readings.json)

## Information the observers need

Use the two independent internal directions at each line. A receiver keeps only the indicated weak positions in the calibrated tree frame. A joint comparison has already undone the electric writes, and relay, colour and field records are unavailable to this receiver. This convention matters for any statement about a minimum. No restriction to local processing is imposed on the retained positions.

For each energy, flatten both amplitude columns into one matrix. Rows index the retained words and columns index the missing words and input direction. The column space is the support of the retained preparation, averaged over a full pair of directions. An effect that accepts this line with certainty acts as the identity on the support. To exclude another line with certainty it must vanish on that support. Thus an exact reader exists precisely when the supports are pairwise orthogonal. The program checks their cross products at all 127 nonempty subsets for each of 14 representatives, verifying the disjoint relabellings and multiplicities against the [binary gain census](../independent_energy/seven_relay.json).

| Number of settings | Unique smallest receiver | Two commuting comparisons that suffice |
|---:|---:|---|
| 60 | 4 positions | Odd exchange on two disjoint pairs |
| 48 | 6 positions | Odd exchange on a pair and total odd exchange on four other positions |

Here total odd exchange means the sum of the six projectors $(I-S_{ij})/2$ on that quartet. The meter measures this sum coherently. Six successive sharp pair records could disturb one another. On the six input directions, a constant and the two commuting readings reproduce the exchange energy exactly. The electric term is common. In the second group even three disjoint pair measurements do not distinguish all three lines with certainty.

## Is the charge fixed there?

The observer counts upper positions in the retained set. With constant colour loads this fixes the enclosed weak charge. **All seven positions** are needed if one also demands a common sharp charge on that reader. There is a stronger statement independent of the apparatus gains.

There are 35 words with three uppers. Let $L$ be the inclusion matrix from triples to pairs that lowers one upper. Its kernel has dimension 14. For a rank-six ensemble of orthonormal charged weak doublet directions, the best uniform mean probability of one prescribed upper count on a proper cut is at most

* $8/9$ on 1, 2, 5 or 6 positions,
* $7/9$ on 3 or 4 positions.

Indeed, compress the count projector to $\ker L$. The sum of the six successes is bounded by the sum of its six largest eigenvalues, by expanding the ensemble projector in its eigenbasis. The receipt evaluates the rational spectra for the maximizing count after checking all counts at each size. Permutation symmetry gives every cut of that size. The result concerns a fixed cut and the six directions together. It allows a common charged part for **two** lines.

## Switch the outside while holding the charge fixed

Check all 35 three-position cuts. Require exactly two lowers, a common two-dimensional support on those three positions and rank one on the complement for each line separately. In the 24 successes, one colour triple makes the shared part carry $-e$ and two more make the remainder neutral. The latter has two orthogonal preparations. The charged arm and its tree connection can stay untouched.

In one representative the core is 123. Apply odd phases successively on 04, 06, 04. The phases are
$$
(-1-2i\sqrt{2})/3,\qquad (1-2i\sqrt{2})/3,\qquad (-1-2i\sqrt{2})/3.
$$
Each pulse is $I+(z-1)(I-S)/2$ with the indicated phase $z$. The first splits the intermediate flag equally. The final two-dimensional image lies wholly in the opposite line and preserves every inner product. The code checks this identity on the full 35-word space without postselection. A single full exchange on 04 instead gives probability $3/4$. With these controls parked the initial line persists on the stationary apparatus. These are supplied pulses between readings with other terms parked. They give no spontaneous decay rate. Treating the line difference as a distinct rest energy of the shared charged part would assign two masses to the same preparation.

## Replay

From the research repository root with the adjacent Collider checkout, run

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.particles.standard_model.charged_lepton_comparison.family_cuts.compare ../large-defect-collider --verify
~~~

The receipt includes both release manifest digests, the camera and the Collider module hash. The [source replay](../independent_energy/SEVEN.md#reproduce) checks the Level 202 addresses against the two mounted archives.
