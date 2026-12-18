# Which distant loops reveal three bits from home 0?

**2a · Observer measurements.** Remove one magnitude bit from each of
home 0's first three opening contrasts. Can a receiver recover that
word from a specified group of loop reports, given the other settings
and the load transfers? **Yes.** On L2, each group at one through
five corner steps recovers all four words. Six steps gives three of
four. Beyond six, this test does not resolve the effect.

**1 · Repair and 2b · agreement.** This is a retrospective test on
[eight unchanged settlements](manifest.json). Homes 0 and 79 or 319
verify matching deliveries. Count each corner once per active origin
write through write 24 or the earlier stop. No new impulse was launched.
The receiver uses records pooled after delivery. The distances below
count edges between corners. They differ from [journal ancestry](JOURNAL_RANGE.md).

[Calculation](field_tag.py) · [All candidate scores](field_tag.json) ·
[Controls and tests](test_field_tag.py)

## A naturally randomized word

At the first opening \(z=\sqrt{s}(\mathrm{lo}-\mathrm{hi})/2\) with
\(s=1/3\) is an independent standard normal per seam. In home 0's
appointment order form
\[
 u=2\Phi(|z|)-1,\qquad b=\lfloor 2u\rfloor,\qquad w=u-b/2 .
\]
Here \(\Phi\) is the standard normal CDF. Keep the sign and the midpoint
of the \(2^{-32}\)-wide bin containing \(w\). Encode the three bits
as \(4b_1+2b_2+b_3\). In the stated continuous law u is uniform.
The concealed word is uniform on eight values given those bins, signs,
the other opening contrasts and the mesh. Conditioning also on all
recorded transfers and the stopping count preserves this property.
The common electric mean cancels from every comparison, and only
fresh contrast signs affect the load history. This independence
would need checking again if detector or hand outcomes steered repair.

Insert each of the eight candidate words using
\(z_b=\operatorname{sign}(z)\Phi^{-1}((1+w+b/2)/2)\) at bin midpoints.
The [predictor](field_tag.py) takes only the mesh, a candidate vector
and the signed load gains. It sees no answer key, hands, hashes,
later openings, loop data, or closing reports. Initialize the links
from the port turns and electric memory at zero. Read the four loop
means before each update, then add the transfer impulse and loop
force and drift the links as in the [receiver equations](READER.md).
This test uses the full nonlinear law. It does not test the separate
[eight-mode approximation](SHORT_WAVE.md).

## Locality control

A corner belongs to shell d if its shortest path to any of the three
corners of home 0 has d edges. Use the two nonzero entries of each
oriented incidence row to build that graph. At lag zero (write 1)
only the three incident links can differ. Updating a link uses its
own previous values, a fixed transfer and its two endpoint loops.
Thus each update extends possible dependence by at most one corner
edge. Turning off the loop force confines the difference to the
original links throughout. The reader checks all eight words in
each history. Every mean is identical before lag d and, without
force, at every remote corner throughout. These are exact locality
checks of the predictor. They give no measured arrival time.

After scoring, the unmasked calculation reproduces the native
[replay](reader.py) exactly on this machine. Using the true word at
bin midpoints shifts the predicted coordinates by at most
\(6.30\times10^{-7}\) against detector SD \(\sqrt3\).

## Scoring only the reports of one shell

For candidate j sum \(-s\|Y-\widehat Y_j\|^2/2\) over the four real
coordinates at each ring and write, with independent read noise.
Normalize the eight exponentiated scores to sum to one. These are
posterior weights in the midpoint model. Sum the log weights of
the actual words over settlements. Under the null that the shell
reports are independent of the hidden words given the retained inputs,
all \(8^4\) assignments are equally likely. Count assignments with
aggregate score at least the observed one, including ties. This exact
conditional enumeration needs no accuracy assumption about the
predictor or independence across shells. Its exchangeability premise
is the ideal randomization law, not secrecy of a public seed or a
claim of exact continuity for floating-point samples.

L2 is primary. The words in booking order are 2, 5, 3, 2.
**Correct** counts unique maximum-weight choices. Gain is the true
log score minus that of uniform guessing, in nats. The final column
uses Bonferroni over all twelve shells, including the source.

| d | Corners | Correct / 4 | Gain | Tail / 4096 | Adjusted p |
|---:|---:|---:|---:|---:|---:|
| 0 | 3 | 4 | 8.313 | 1 | .00293 |
| 1 | 8 | 4 | 8.318 | 1 | .00293 |
| 2 | 13 | 4 | 8.318 | 1 | .00293 |
| 3 | 18 | 4 | 8.318 | 1 | .00293 |
| 4 | 21 | 4 | 8.227 | 1 | .00293 |
| 5 | 21 | 4 | 8.316 | 1 | .00293 |
| 6 | 21 | 3 | 3.862 | 13 | .03809 |
| 7 | 21 | 0 | −1.053 | 2237 | 1 |
| 8 | 18 | 1 | .262 | 1036 | 1 |
| 9 | 11 | 1 | .053 | 1435 | 1 |
| 10 | 6 | 0 | .003 | 1719 | 1 |
| 11 | 1 | 0 | −.001 | 3286 | 1 |

Without L2-6093 each shell 0–6 gives 3/3, adjusted \(12/512=.02344\).
On L1 the words are 5, 7, 5, 7 and correct counts by shell are
3, 3, 2, 3, 1, 1. Shells 0–3 have adjusted \(p<.05\) over six shells.
These are separate sensitivity comparisons. The same word is tested
repeatedly. The correction does not cover other questions posed to
these archives.

Recovering a tag with these auxiliary records establishes detectable
dependence at a separation. It does not give a relay that can choose
that word, a propagation speed, calibrated light cones, or proof
that the low modes alone carry the effect.

~~~sh
python -B -m model.candidate_laws.unison_loom.field_tag
python -B -W error -m pytest -p no:cacheprovider -q model/candidate_laws/unison_loom/test_field_tag.py
~~~
