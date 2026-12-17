# What does the field measure between X, A and B?

**2a · Detector reading.** On the [seven registered holders](field_positions.md), test first response on any electric seam and the response to two independent magnetic launches. The ordinary first detections fit **both** proposed XA/AB ratios, 0.73030 and 0.81650, under the same calibration. Signed pulse shapes distinguish equal candidate lengths.

**2b · Shared distance.** A particular combination of two response streams recovers a line of six reporting positions. The index of its output fails both candidate flight laws. The clocks date complete field writes. No fraction of a write or conversion to proper time is measured.

[Exact responses](seven_light.json) · [Calculation](seven_light.py) · [Independent checks](test_seven_light.py) · [Identities](SevenLight.lean)

## Which records?

Use 20261203-electric-seams-v1, level202-r3000, seed 2026120202, manifest SHA-256 4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47. From [the mounted extract](strand_chart.json) and [the held placements](strand_seven.json) take X,A,B,C,D,E,Y at 1597177767, 1597177764, 1597177784, 1597177736, 1597177739, 1597177737 and 1597177742. The [P and Q ranges](field_seven.json) are opened after the transfer calculation.

This is a computed follow-up. Keep the positive holder fixed after the switch to the free face operation. At each home prepare a magnetic difference equal to the signed incidence column \(C^\top e\) for one outward seam on a fresh copy, with zero electric difference. The receiver asks for each outward signed electric response against a matched blank. These extra launch and readout settings are supplied. C has only two enrolled seams. Each other holder has three, with the three differences summing to zero.

With face areas \(A\), signed incidence \(C\), and \(P=CA^{-1}C^\top\), the unit response satisfies

\[
 H_0=0,\qquad H_1=P/3,\qquad H_{n+1}=2H_n-H_{n-1}-PH_n/9.
\]

The initial face support has depth at most one in the registered window. Each write after the first adds at most one ring. The five-ring extract suffices for five writes. The independent test steps both face and electric variables on the 866 seams and 189 faces. The same columns on guide seams equal three times the successive increments of the electric difference of two held placements, right minus left, with no extra magnetic launch. The two preparations agree on those columns through write five.

## What the detector dates

Let \(M\) be the first write with any nonzero block entry. The weakest such block has maximum absolute entry \(1/162\). For a continuous hidden date in \(M-1<T_{ij}\le M\), both rulers fit every self and cross comparison using

\[
 T_{ij}=0.259d_{ij}+h_i+h_j,\qquad h_X=h_Y=0.437,\qquad h_{\rm other}=0.005.
\]

The margin exceeds 0.0085 writes. Each squared range between the two tables also fits by monotonicity. The example assumes equal write durations and free stationary offsets. It does not determine a speed.

For the two-direction comparison omit C. At each remaining home use two outward slots in local order. Put \(H(z)=\sum_{n\ge1} H_n z^{n-1}\) for the chosen two-by-two block and \(D=\det H(z)\). At write \(n\) register the coefficient of \(z^{n-1}\) in \(D\) by causal convolution. Let \(N\) be the first nonzero index of this output. The first two slots give the following records.

* The five pairs XA, AB, BD, DE, EY alone have \(N=1\) among distinct sites. The resulting path determines its order up to reversal. All ten other pairs give the number of links in the path. At \(N>1\) every leading coefficient is \(-1/(2\cdot9^N)\).
* Stable local linear filters at launch and reception multiply \(D\) by their determinants. If nonzero, their leading orders add. Thus \(1+(N_{ij}+N_{ji}-N_{ii}-N_{jj})/2\) recovers the same line for distinct sites. A filter suppressing a direction can break the inference.
* At unit gain with error \(0.5\cdot10^{-6}\) per signed sample, the absolute coefficient error through onset is below \(1.1\cdot10^{-6}\). The product bound is \(\epsilon(|a|+|b|)+\epsilon^2\) per term. Threshold \(4\cdot10^{-6}\) separates all onsets. Recalibrate noise for other filters.

Allow any hidden date in each output window. Subtract the two self dates from the sum of the forward and reverse dates. The result exceeds six for XY and is below two for BD, contradicting either common-speed prediction because \(d_{XY}<2d_{BD}\). Stationary endpoint delays cancel.

**Why the detector matters.** At XY a full-rank block arrives at write three. Its determinant contributes at write five because both series start at degree two. The second independent direction has index \(N-M+1\) by factoring out the common initial power and using a nonzero entry as pivot. Those indices separately admit both rulers with scale .365 and offsets .26, .34, .026, .026, .34, .26 on XABDEY. The convolution result therefore concerns the chosen filter.

## Can a common pulse profile measure range?

For the two-direction determinant or a scalar signed measurement form \(R=D_{ij}D_{ji}/(D_{ii}D_{jj})\). Remove its leading monomial and constant. The first two log coefficients of \(1+az+bz^2+\dots\) are \(a,b-a^2/2\). Local filter terms cancel. These signed coefficients measure shape.

For the single forward guide seam at each home the first log coefficient is −2/27 for XA and +4/27 for AB. A common coefficient times positive range cannot give both signs. With two directions the XA to AB ratio is 6/11, while EY to DE gives 5/11. Neither equals either proposed ratio. AB and DE have the same first coefficient but second coefficients differing by 1/432. The affine minor from XA, AB and DE is −5/7776, excluding a logarithmic propagation profile affine in a single range in any dimension. An independent check mixes both local channels with memory and retains the coefficients.

The first three response matrices lie on grids with denominators 6, 108 and 11664 from the incident and neighbouring face areas. The error of at most six millionths from scaled placement increments allows exact rounding on this calibration. Directional scattering, extended apertures and other time or response laws remain open. An independent calibrated sub-write delay or a verified relation between pulse shape and distance would distinguish the proposed rulers.

## Replay from reverse-engineering-reality

~~~sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
.venv/bin/python -B -W error -m "$m.seven_light" | cmp - "$k/seven_light.json"
.venv/bin/python -B -W error -m pytest -q --import-mode=importlib "$k/test_seven_light.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/SevenLight.lean")
~~~
