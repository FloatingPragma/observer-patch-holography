# Two neutral labels, two branches and a held receiver

**The split at G changes after a second encounter.** Both origin labels travel on the same trial. The change survives separate gains for each origin and receiver. Both complete local source readings can also stay fixed while the split changes. A third receiving station distinguishes two such explanations of the same split contrast.

[Calculation](fork_marker.py) · [Interval results](fork_marker.json) · [Independent word replay](test_fork_marker.py) · [Source records](../row_26/matched_sources.md)

## 2a · What H, I and G compare

Use the [nine registered holders](../row_26/nine_markers.md) on Level 202, radius 3000, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The archive identifies the contacts. Supply preparations, aligned starts, repeated visits with waits, sufficient records and terminal stock detectors for this simulated follow-up.

* On one set of copies measure the [two source switches](../row_26/matched_sources.md) before changing any stocks. Use the stationary reference and the traceless cosine modes \(Y_1,\dots,Y_4\) of the original sweep, divided by 42, with dial norm \(\|t\|_1\le1/16\). The main comparison is high minus low on \(t_1=\pm1/16\).
* On other copies take the joint six colours HGIFBA at the same cut before DG. Set CDE aside without selection. Load C with a lower, D with the unique vacancy 0 and E with the unique upper 4. Supply one parked lower at [V](aperture_delay.md) and hold H→V at +3 thirds. All other exterior readings vanish. The outward internal readings on CB, CD, DE, GI, DG, GH, BF, BA are −3, 0, 0, −1, 0, 2, −1, −1 in thirds.
* Begin a **new** [material release](../../SPEC.md#the-local-comparison). Count (CB,GI), (CD,BF), (DE,BA), DG, GH, then repeat. On fresh copies at each stop H and I report the local label. Reserve G's same-stop answers. Keep every trial, including double misses. EH means the frequency of upper at H. DH uses vacancy at H. Interchanging 4 and 0 throughout commutes with the release since both have charge zero. Reversing their initial positions exchanges the two predictions exactly with unchanged electric histories. The labels coexist and can interfere through different routes. They do not measure isolated single-probe propagators.

Neither label can be emitted by the six colours. Each first reaches G on write four, H on five and I on six. At six the H,I,G probabilities for either origin are proportional to
\[
 (h,(1-h)i,(1-h)(1-i)),\quad
 h=P(5),\quad i=P(-1),\quad
 P(d)=g^2\sin^2(k)/k^2,\quad k^2=g^2+(d/216)^2,\quad g=\pi/4.
\]
Every label reaching G has to cross DG. On GH and GI the squared electric changes for moving it out are 5 and −1. There is just one passage, so the split is independent of the incoming frequency. The receipt gives EH=.12495667 and EI=.06250117, both unchanged between preparations.

## At write eleven

With no earlier measurement, compare the following frequencies on the joint preparation. Slopes refer to one unit of \(t_1\).

| Receiver | E frequency | E slope | D frequency | D slope |
|---|---:|---:|---:|---:|
| H | .32622108 | +.00067094 | .05764173 | −.00005053 |
| I | .09368761 | −.00047605 | .03364875 | −.00017865 |
| G | .06461765 | +.00142229 | .09457631 | +.00050724 |

Set \(L_X=\log[(EX)(DI)/((EI)(DX))]\). The high-minus-low change of \(L_H\) is **+.0003381823**. Any positive multipliers of the form origin gain times receiver gain cancel, even if they drift between preparations. Additive leakage, misclassification or gains specific to a particular pair require calibration. The independent held prediction is \(\Delta L_G=+.0020524578\). For the nominal probabilities, errors of at most \(10^{-6}\) per frequency give less than .000243 absolute error per log contrast by the mean value bound \(8\times10^{-6}/(.033-10^{-6})\). This is a resolution target.

**A matched alternative.** Form three rows of four slopes, the two local switches and EH+EI. Normalize their signed cofactor vector to unit absolute sum and choose the sign giving positive EH slope. The result is approximately
\[
 v=(.13236230,-.26693904,.33837790,.26232077).
\]
The [six local permutation checks](../row_26/test_probe_paths.py) fix each whole rotation-invariant triple from its switch on these inputs. Thus at \(t=\pm v/16\) both triples are unchanged, as is EH+EI, yet EH rises by .000042565 and EI falls by exactly the same amount. The cofactor definition gives exact cancellation. Rescaling v by a number between .954 and .955 matches the first experiment's \(\Delta L_H\) exactly by continuity, while \(0<\Delta L_G<.00013\) throughout this interval. G breaks the ambiguity. As a separate control, preparing the two triples independently with the same local marginals reverses the EI slope on the first dial to +.00056999.

The calculation sums paths of all six original colours. Each layer pays every electric price once. Interfere paths only at identical ordered terminal positions of 0, 4 and the lower, tracing relative permutations using [the singlet moments](../row_26/probe_paths.md). Interval arithmetic certifies rounding to units of \(10^{-15}\) in the receipt and the bracket above. The tests also exponentiate the sparse generators on 3,024 stock words for a one-exceptional-colour preparation in both origin assignments.

## 2b · What moved?

H and I are distinct holders 1549354375 and 1549354418 on G's ports 3 and 1. In the [signed pilot frame](../row_26/seven_flow.md) their unit vectors have inner product \(-1/\sqrt5\). With calibrated relative gains, the angle from port 3 of E's frequency-weighted direction is \(\arctan[2(EI)/(\sqrt5(EH)-EI)]\) on these arms. It changes by −.00027761 radians on the first dial. This is a direction assigned to two terminal frequencies. The same fixed contacts, clocks and pilot bearings give every response, including the alternative with unchanged local sources. Independent geometric bending or a proper delay would require a propagation comparison that excludes this material redistribution. No free light, geometric surface or gravitational coupling is inferred.

~~~sh
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.fork_marker
~~~
