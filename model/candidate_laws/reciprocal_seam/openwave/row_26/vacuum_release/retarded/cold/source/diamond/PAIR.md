# Can subtracting two radii rescue the entropy calibration?

**The subtraction is important.** A source spread across a region can miss the point-source prediction at every radius yet return exactly the right total work. The [ordinary magnetic detector](NOTE.md) still falls short after this subtraction. The result concerns that choice of records. The full gravity implication can use any justified identification of the common regional entropy.

[Replay](pairs.py) · [Readings](pairs.json) · [Checks](test_pairs.py) · [Finite algebra](Pair.lean) · [Gravity implication](../../../../../../experiments/modular_monopole/Monopole.lean)

## The comparison

Use the same high-minus-mixture transfer, clock, two waits and measured powers as the [magnetic interval](NOTE.md). Keep all three radii and pulse widths. Let $h_R$ be the measured slope per unit work divided by $L=R/c$. Assume for this test the compact flat ball kernel with support inside both balls and a common work calibration. The required leading expression is
$$
 R^2 h_R=\pi R^2-m ,
$$
where $m$ absorbs the entire signed second moment per unit work. No assumption about the sign of that moment is necessary. For any $a<b$ the inferred fraction of the independent work is then
$$
 Q(a,b)=\frac{b^2 h_b-a^2 h_a}{\pi(b^2-a^2)}=1 .
$$

This uses the support identity of the two-radius theorem. A passing pair checks this identity only. It does not establish stationarity, identify the proper balls, evaluate boundary stress or convert the result to an acceleration. The replay compares all pairs of 42, 48 and 55 pitches, at waits 334 and 392, with each of three pulse shapes. Gain and signed-moment controls distinguish a work error from moving work inside the inner ball.

| Clock used in the powers | Minimum fraction | Maximum fraction |
| --- | ---: | ---: |
| Ordinary comparison count | 0.46955 | 0.61326 |
| Actual cumulative drive | 0.39467 | 0.61326 |
| Interval labels on the blank | 0.58551 | 0.95734 |

Endpoints are rounded outwards. The change of magnetic regulator shifts the ratios by less than 0.00055. The last column of the original experiment, using interval labels, can approach unit fraction for wide pulses in the continuum. It measures a calibration on the blank. The insertion on the actual source carries the cumulative drive.

## Different pulses at the two radii

On a plateau the [positive-frequency bound](NOTE.md#test-the-transfer-with-an-ordinary-detector) gives $0\le h_R\le 8/\pi$ for every nonzero smooth real pulse supported in the time interval. Using the same scaled shape at both radii gives $Q\le8/\pi^2$. Allow instead an arbitrary different pulse at each radius. At the pair $a,3a$,
$$
 Q(a,3a)=\frac{9h_{3a}-h_a}{8\pi}\le\frac9{\pi^2}<0.913.
$$
Thus no choice in this class can pass the compact-source calibration at all radii. The [Lean proof](Pair.lean) checks the cancellation and this bound with both slopes divided by $\pi$, conditional on the detector inequalities. The triple-radius check is analytic in the plateau limit. The finite measurements above include the ramp and have different radii.

## Why a change of clock at each radius needs a separate argument

For two centred intervals with a common central event, the stationary blank labels normalized to unit central rate have derivative $1/(1-x^2/R^2)$ at time offset $x/c$. At $x=21$ the requirements for 42 and 55 pitches are 1.33333 and 1.17067. A single exposure schedule misses at least one by 0.08133. This control uses nested intervals centred on one event, separate from the finite trials ending at a common wait. Regional modular flows may differ. To use those flows one needs to show how the same source records transform under each of them. Retiming the drive separately would change the preparation.

Run from RER.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source.diamond
python3 -B -W error -m "$m.pairs" --verify
~~~
