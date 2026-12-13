# Can three charged groups identify a launch after the companion rejoins?

**Yes, with abstentions through count nine.** The observers can identify either launch without a wrong tag even after two contacts with the former companion. A complete record succeeds on over 10.7% of neutral launches and over 0.07% of positive launches. At count ten both wrong tags occur. A collective sign comparison persists longer.

[Terminal readings](nine_release.json) · [Propagation](nine_release.py) · [Independent gate and margin checks](test_nine_release.py)

## Recognize the original answer

Start from the two lowest [parked-companion preparations](../row_15/nine_meter.md), one for each companion label. The ten occupied holders run from 1557806147 to 1557806862. The archived contacts and priorities come from Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated follow-ups, with the preparation and detectors supplied. Restore the exchange on link 8 before A, keep the zero exterior, every write and the parked faces. Count continuing records including waits. Stop fresh copies once at a chosen count.

At release the first nine seats carry one U and two L for N or two U and one L for P. Each also has six positive colour labels C. The tenth seat holds the remaining U or L. Give the first nine seats to three consecutive groups of three. Each group checks for two C and tests the sign of exchanging their colours without copying the names. A valid group reports even and the charge measured from the two bounding fluxes. In the registered table CCU gives +2/3 and CCL gives −1/3 in units of e, in any order.

* If the first two groups both report −1/3, answer N. If both report +2/3, answer P. Otherwise abstain. The [third sign](collective.md) must be even on the last two positives, wherever they are.
* For a complete tag require the third group itself to pass. The charges must then be (−1/3, −1/3, +2/3) or (+2/3, +2/3, −1/3) by inventory. Count every abstention as a miss.

| Through count 9 inclusive | N success per launch | P success per launch |
|---|---:|---:|
| First two reports | > .219 | > .003 |
| Complete tag | > .107 | > .0007 |

A simpler guess takes the total charge on any three passing groups. On P at count 7 this gives .03845 neutral versus .03238 positive per attempt. Keeping the order of the charges matters.

## Why the zero errors end

Compare the restored and parked evolutions at each count by multiplying the former by the adjoint of the latter. Before link 8 first opens at count 3, they agree. Then the relative operation affects seats 8–9. Its left edge can move from j to j−1 only when link j−1 next acts. In order it reaches seat 7 at count 6, seat 6 at 9 and seat 5 at 10. Electric waits on each affected link stay in chronological order. Other cut phases commute past its exchanges. With the right exterior fixed, the affected fluxes are determined by this suffix alone.

Thus the entire first six seats have the parked statistics through nine, when read without conditioning on the suffix. The parked N cannot put two U there, nor P two L. Adding a third-group requirement cannot create a wrong answer. Also through eight the affected suffix contains at most two positives, since the parked companion is weak. Swaps there can only preserve positive order or swap ranks 5 and 6, preserving the three rank signs. This argument allows arbitrary initial colours with the stated companion and inventory. At count ten the complete N tag on P occurs with probability .001321 and the P tag on N with .000115.

## What survives the wrong labels?

Let B require two positives in each of the three groups and T also require all three signs even. Allow all six spatial orders of the two sets of three charges combined. On any incoherent mixture of [two independent colour determinants](collective.md), even with a partition chosen separately for every layout, Pr(T) ≤ Pr(B)/2. Six of the ten assignments force an odd pair and four give probability one half. A coherent combination of different partitions need not obey this inequality.

For every superposition or mixture of the two supplied launches, Pr(T) exceeds .070 through count 12 and .030 through count 18. **Pr(T) − Pr(B)/2 exceeds .023 through 12 and .0009 through 17.** On P at count 18 it falls below −.010. All windows are exploratory. This distinguishes the terminal reading from independent mixtures. An earlier split followed by interaction is still possible.

With just a coherent T flag, the [left-inverse recovery argument](steady_pair.md#why-the-bounds-have-no-last-sweep) returns the two-amplitude input with success .030 through count 18. The least squared singular value is Pr(T) minimized over inputs. Multiply the left inverse by √.030 to obtain a contraction. This requires a calibrated receiver for the chosen count, including phases. Reading individual charges first destroys the guarantee. No interpretation as long-lived proton and neutron species or physical separation work follows.

## Replay

Every four-entry record gives the N and P scores, the magnitude of their off-diagonal entry and the minimum over normalized inputs, in billionths. A relative phase convention cancels from the latter two. Separate equal sums with relative phases 1 and i would reconstruct them from frequencies. The calculation compresses each detector directly. For the [line calibration](../row_15/nine_meter.md) the residual-to-gap ratio below 2 × 10⁻⁷ gives under 3 × 10⁻⁷ column error. Allow 10⁻⁵ per unit effect including numerical propagation and reconstruction, twice this for the difference. The exact support argument assumes ideal label and sign detectors.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_nine_release"
~~~
