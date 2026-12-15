# Can a stationary colour clock and a pulse count mimic gravity?

**Yes, even in the right ratio.** On a registered nine-holder guide, G sees one preparation change the trigger frequency while every active pair clock stays fixed, and another change two clock readings relative to each other while all single sighting frequencies stay fixed. A designed combination mimics one exterior prediction in the [release comparison](release_count.md). The two readers need independent physical calibrations.

[Exact calculation and controls](test_nine_markers.py) · [Contact reports](seven_registration.json) · [Field ports](../row_27/fork_light.json) · [Two receivers](../row_27/shared_light.md)

## 2a · Same preparations for both records

Extend [A through G](seven_flow.md) by H = 1549354375 and I = 1549354418. Use release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. G's report includes both additional priorities and the reciprocal offers. Hold the exterior fixed and repeat the internal schedule

    BC and GI,   CD and BF,   DE and AB,   DG,   GH.

Count each holder's continuing writes, waits included. Use a single marked colour among eight identical backgrounds of equal charge. These are exact follow-ups with supplied preparations. At each stop use a fresh matched trial with no earlier checks.

* **Pulse.** Ask G and I whether the mark is there. Count one trigger if either says yes and zero otherwise. Keep all trials. At a trigger the corresponding holder can send a unit pulse on G3 or reversed I8 with the matter held. The [field incidence](../row_27/fork_light.md) is identical on both, from the merged face to the same hexagon. For example H at port 8 has mean first response C/3 after background subtraction, where C is the trigger probability. The detector and the field step are supplied. No shift of travel time is involved.
* **Contact.** Immediately before each active turn, read its odd probability p by [equal answers in four common bases](one_visit.md), p = 1 − 2 Pr(equal). A supplied frame lottery makes the modular calibration explicit. Choose one of the twelve basis vectors uniformly for the background and either other vector of that basis uniformly for the mark. Share this frame for the release. Use the frame for sightings, pool without the label for pair tomography, and draw the comparison basis independently.

The pooled pair is (1−p)Π₊/6 + pΠ₋/3 for the even and odd projectors. Indeed the averaged equal-background projector is Π₊/6. With mark and background it is (Π₊/6 + Π₋/3)/2, and the cross term multiplies this by the swap. Thus the formula includes coherent launches. The actual turn gives odd phase −π/2 relative to even. Near p=1/9 the corresponding magnitude in modular units is

    h(p) = π / [2 log((1−p)/(2p))].

It refers to the pooled two-holder algebra. G compares DG and GH at successive appointments. Neither a wait duration nor a ratio of proper clocks follows from these phases.

## Two independent steady changes

Let F be the five-write operator from the stated first cut. Each active ij acts by I−(1+i)P with P=(eᵢ−eⱼ)(eᵢ−eⱼ)†/2 on the one-mark sector, up to a common phase removed at each turn. Form X,Y from the coefficients on I, Re F, Im F, …, Re F⁴, Im F⁴, using Hermitian real and imaginary parts.

    X = (334,252,544,−320,364,−264,−96,16,−144)
    Y = (110,−36,208,−152,−56,48,−96,32,32)

Prepare (I+tM)/9 for M=X or Y. Both M commute with F and have zero trace. The traces tr(M²) are 2106 and 120, so |t|≤1/48 and |t|≤1/12 respectively suffice for positivity. Conjugating through the five prefixes gives the following exact slopes multiplied by nine. All frequencies start at 1/9.

| Change | Sightings ABCDEFGHI at every stop | Active odd in order BC GI CD BF DE AB DG GH |
|---|---|---|
| X | −4,5,−4,5,5,−4,5,−4,−4 | 0,0,0,0,0,0,0,0 |
| Y | 0,0,0,0,0,0,0,0,0 | 0,−2,0,−2,−1,−2,1,−2 |

The test computes these linear readings on all nine coefficients. With normalization each family has rank seven and together they have rank nine. Stationarity repeats the equality indefinitely on the unmonitored preparations. At opposite endpoints of the stated ranges the trigger frequencies on X differ by 1/216 and GH match frequencies on Y by 1/54. Absolute errors below half the respective differences resolve the controls.

## 2b · How to reject the false positive

Try replacing the two elapsed times by h(DG) and h(GH) and the weighted event count by C. At t=0 write b=9/(8 log 4). The changes of log[h(GH)/h(DG)] and log[C/h(DG)] are

    X       (0, 1/2)
    Y       (−3b, −b)
    14bX−Y  (3b, 8b).

The last choice exists for sufficiently small |t| and deliberately imitates the predicted k/z = 8/3 on the 1/4 to 1/2 vacuum band. Even fixed positive sighting weights on G and I only rescale the X count slope to (5w_G−4w_I)/(w_G+w_I), vanishing for one special ratio. This is a detector control. The field incidence, conditional response to each launch and schedule all stay fixed.

For the physical test require the same two fronts timed by independent stationary clocks on the source and blank trials. Calibrate [coverage and event density](shell_events.md) separately from the chance that the source launches a pulse. Here a trigger can change at a fixed number of continuing records. This rules out identifying these two raw proxies with the needed geometric readings solely from their ratio. It leaves the physical response to the compact scalar source open.

Run from the repository root with `.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.openwave.row_26.test_nine_markers`.
