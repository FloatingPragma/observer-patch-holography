# A measured flash footprint at fixed surveyed volume

Two exterior stations buy a flash. Three receivers wait for twelve payments each on their own clocks. Do the receivers that can detect the flash span a triangle? **With one grant per emitter, they do exactly when both writers recorded zero. With two grants per emitter, they do whenever the second writer recorded zero.** The receivers keep the same independently priced triangle and tetrahedron in all four writer preparations. Here a flash means an intervention distinguishable in an observer's journal. Its path and physical speed remain to be measured.

## What the receivers can distinguish (2a, 2b)

At Z’s identified acknowledgement, use fresh copies of the four early and four both-late source preparations. Give the exterior emitter or emitter pair its new grant or grants. On matched copies give the same total to a distant station, or leave the ongoing traffic untouched. The four survey vertices each count twelve further receipts and keep the interleaved issues. Compare each observer with its own untouched prefix. No common date or equal duration per receipt is needed.

We first tested all six distinct working neighbours outside the four vertices one at a time and selected the two indicated by their response at different receivers. The table tests those held choices when both emitters are activated on **one** copy. It also tests doubling their dose. [Initial design](PLAN.md) · [Forecast before the paired and two-grant runs](HELD.md)

| Writer A and B | One grant each at …364098 and …364100 | Two grants each |
|---|---|---|
| 00 | L, M, R | L, M, R |
| 01 | M, R | M, R |
| 10 | L, M | L, M, R |
| 11 | M | M, R |

L, M and R are …152129, …364103 and …788033. Z’s own twelve-receipt record stays the same on every illumination. M can tell a paired flash from dark even without knowing the writer word. Comparing all three full prefixes distinguishes all four writer words with the flash on, at each dose. The patterns in the table record *whether* the individual prefix changed relative to its matched baseline. Both-late jobs give the 00 responses. The equally funded distant control and no-pulse control have indistinguishable local prefixes through all three registered gates (4, 8 and 12 receipts).

## How much area do the responding receivers span?

Define the footprint as the planar area spanned by the outer receivers that distinguish the flash. Three responsive points give a triangle; two or fewer give zero area. Independent 96-grant purchases at all four vertices put the three outer squared distances at (288, 310, 286)/288. Heron’s formula gives triangle area √451/48 ≈ 0.442433 in square work units. All eight preparations give the same total tetrahedron area 1.426868 and volume 0.0854894. Keeping the volume fixed costs no mixing adjustment. [Paid survey and acknowledgement](../../README.md)

| Measured source ensemble | Mean footprint, one grant per emitter | Mean footprint, two grants per emitter |
|---|---:|---:|
| Writers usually agree | 0.193564 | 0.221216 |
| Writers usually disagree | 0.027652 | 0.221216 |
| Independently prepared writers | 0.110608 | 0.221216 |

The first column weights the complete triangle by the observed fractions 7/16, 1/16 and 1/4. The second weights it by 1/2 in every case. Real bilateral payments determine which receivers respond. The area interpolation between the three responding point detectors is the specified Euclidean work construction. No continuous silhouette or displacement between detectors was observed.

## Which reference would this select?

On the measured fair-pair family, let t be the probability of agreement. The word entropy is ln 2 + h(t), where h is binary entropy in nats. If the one-grant footprint is used as the boundary in a proposed generalized entropy, its mean is Ft/2, with F = √451/48. At fixed surveyed volume the derivative of S + ηA with respect to t is ln((1−t)/t) + ηF/2. Given a positive independently measured η, this selects a unique t above one half. At two grants the measured mean footprint is F/2 for every fair-pair mixture (by the four conditional responses). The same stationarity test now selects exactly one half for every finite η. Multiplying either dose’s footprint by a strictly positive constant leaves this disagreement for positive η.

This is a concrete positive response to the writer correlation at one exposure, with a controlled change of sensitivity at the other. A fixed proper boundary in the gravity theorem requires an independent relation between these detector areas, physical lengths and fixed proper volume. Selecting one dose’s stationary mixture would supply that choice. The experiment does not yet select the physical vacuum, a gravitating amount, or the motion and light that galactic observers measure. [Source entropy independently reconstructed from two journals](../entropy_meter/README.md)

Run `python3 -ISB read.py` to match the tickets, test the gates and recover both areas. Regenerate the four archives in the simulator environment using `python -IB acquire.py` with no flags, with `--held`, with `--paired`, and with both flags. [Single emitters](books.json.gz) · [Single emitters at two grants](held.json.gz) · [Paired emitters](pair-books.json.gz) · [Paired emitters at two grants](pair-held.json.gz)
