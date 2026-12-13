# Can a receiver distinguish a timed sequence from the same average charge?

**Yes on these isolated three-holder releases.** Pair two receiver reports taken two local counts apart on independent copies. Compared with independently shuffling their stop counts, two negative answers together become less likely when the source released a negative stock and more likely when it released a neutral one. A copy of every intervening position removes almost all of this timing effect.

[Sources and short controls](follow.md) · [Journal matches](follow_arrival.json) · [Timeline generator](long.py) · [Named readings](long.json) · [Independent calculation](long_test.py)

[Radius 13,952 and twenty outside triples](long_13952.md) · [Complete spheres](complete.md) · [Waiting link calibration](calibrate.md)

## Which history?

At radius 7,904 the archive supplies the eleven matched catalogue triples and eight additional triples in the interior panel. In each case observer 0 received all three **initial loads**. The two local contacts record a strict formation A–H and a quiet A–B comparison with a vacant B. The booked transfer and inverse belong to a separate matched cohort. The [source table](follow_arrival.json) records observer 0's version, slot and load for each origin.

On a prepared copy A, H and B each append a release record. Count subsequent continuing records at each holder, including waits. Align their counts and alternate the two contacts in their recorded priority order. The initial weak signs come from the sharp comparison. The two link references, fixed exterior, isolated guide, alignment and duration are supplied as in the [four-count experiment](follow.md#the-v4-comparison). Each terminal measurement uses a fresh copy with no intermediate inspection. The marked control copies the whole word after every visit onto distinguishable, unread records.

The local timelines extend through count 13,952 on each of these preparations. The archive used here ends at version 7,904 on observer 0's own journal. The numbers 2,582, 3,000, 7,904 and 13,952 choose convenient ends of local comparison windows. They supply no conversion between these two clocks. The large slice provides the preparations. Each release evolves just three holders.

## A coincidence test

For each interval use all even stops after the preceding endpoint through the stated end. At stop t let p(t) be B's probability of the negative lower, also the probability that the outward change from A to B reaches +3 thirds relative to the initial gate reading. The two reports agree by local charge balance. The exported series also contains the probabilities of a lower at A and H, either weak stock at B and the odd sign of the complete A–B exchange.

Pick t uniformly with t and t+d in the same window. Ask B on independent copies at the two stops. The chance of two negatives is the mean of p(t)p(t+d). Independently draw the two stops from those same respective lists. Now the chance is the product of the two means. Subtract this second chance from the first and call the difference D(d). This compares timed ensembles. It gives no joint trajectory for one repeatedly observed stock.

Two examples use the zero gate reference, with the same order A–B then A–H. These are B's calculated probabilities on even stops 7,906 through 13,952.

| Receiver B | Source A | Two counts apart | Shuffled | Difference |
|---|---|---:|---:|---:|
| 1442341207 | Lower | .065064 | .075782 | −.010718 |
| 1472864931 | Upper | .138873 | .117069 | +.021804 |

Across four windows and all sixteen combinations of source charge before and after opening, contact order and gate reference (0 or −1), D(2) is below −.0051 for a lower at A and above .0113 for an upper. D(8) is below −.012 in both groups. With intermediate marks, |D(2)| is below .000024 and |D(8)| below .000001. The test declines to classify when |D(2)| < .003 or D(8) > −.006. Otherwise a negative D(2) predicts +3 at A in the booked comparison and a positive D(2) predicts zero. Absolute error under .001 per coincidence probability suffices at these margins.

The lags and thresholds were chosen during exploration. The mean charge itself can differ between preparations. Independent shuffling specifically preserves the two marginal means, isolating information lost when the stop pairings are discarded. The numerical experiment uses the archival sharp sign to initialize the release. Agreement with the booking tests a conditional prediction and supplies no independent discovery of that sign.

## Check the long propagation

The code separately propagates amplitudes and marked probabilities through each visit. The check constructs each two-word rotation independently, including the idle electric phase. Every real and imaginary coefficient is enclosed within 1/K of its stored integer multiple of 1/K, with K = 2⁶⁰. Multiply by integers and round down once per output component. There are at most twelve complex entries per visit, so the operator error is at most √24/K by the Frobenius bound. Rounding contributes at most √12/K. Unitarity then bounds the accumulated vector error by 32n/K through visit n by induction, since the computed norm remains below two. This is below 4 × 10⁻¹³ at the final stop. Projector probabilities differ by at most the vector error times the sum of the two norms. Integer products and sums give the two coincidence comparisons before final division.

## Replay

Release `20261203-electric-seams-v1`, seed `2026120202`, radius 7,904 manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. From the research repository use the first two commands for the deposited examples. The last exports every count through 13,952. Change the input to another checked arrival file to include its interior and outside cases.

~~~sh
module=model.candidate_laws.reciprocal_seam_v4.openwave.slice202
dir=model/candidate_laws/reciprocal_seam_v4/openwave/slice202
.venv/bin/python -B -m "$module.long"
.venv/bin/python -B -m pytest -q -p no:cacheprovider -W error -o consider_namespace_packages=true "$dir/long_test.py"
.venv/bin/python -B -m "$module.long" --input "$dir/follow_arrival.json" --output /tmp/long.json --traces /tmp/long.npz
~~~

In the JSON each example names its owners, local contacts and two panels in gate reference order 0, −1. Identical detector histories share a panel. With the radius 7,904 input the nineteen triples give twelve distinct panels. The optional NPZ contains one matrix per panel with rows in count order, column names, example mapping and source digest.
