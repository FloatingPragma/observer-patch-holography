# Four branch contacts distinguish field onset from flight

**2a · Measurement.** Hold a positive charge at the two ends of a branch on separate copies. On two other branches ask how the electric readings change with the placement. Two responses appear at the first field write. Their corresponding launch and detector seams each share one face. The other two responses appear at the second write.

**2b · Shared geometry.** The first detections do not time constant-speed travel on the eleven-site material ruler. This remains true for arbitrary stationary delays at each end and arbitrary positions along the participating branches. All eleven-site windows of the full magnetic survey admit a common nonlinear delay law.

[Guide](rail_signals.json) · [Pulse records](rail_light.json) · [Calculation](rail_light.py) · [Checks](test_rail_light.py) · [Inequalities](RailLight.lean) · [Two-channel comparison](seven_light.md)

## Which reports enter?

Release 20261203-electric-seams-v1, level202-r3000, seed 2026120202, manifest SHA-256 4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47. The [local chart](strand_chart.json) supplies the enrolled contacts and cyclic slots. The first seven are XABCDEY on the [seven-site release](field_positions.md). Extend at A, B, D, E to a, b, d, e respectively. The [material-motion receipt](rail_motion.json) uses GABCDEHJKLF for XABCDEYabde. Both measured distance tables agree with the comparison below within \(2\cdot10^{-13}\).

| Branch | Parent | Child |
| --- | ---: | ---: |
| Aa | 1597177764 | 1597177432 |
| Bb | 1597177784 | 1597177787 |
| Dd | 1597177739 | 1597177738 |
| Ee | 1597177737 | 1597177414 |

This calculation uses the registered tree of ten links and the fixed exterior of the positive charge rooted at X. The receivers are the outward branch seams. These follow-up readings are additional to the two exterior taps of the guide measurement. No booking moves a signal after release. At the switch to the field operation the material is held. A field write is a matched comparison event. The material release clock has no assumed conversion to this clock.

## Two direct experiments

1. For a launch from a or d compare the placement at the child with the placement at the parent. Their electric difference initially equals minus the outward unit link. The initial magnetic difference vanishes. On e and b read the change of the electric difference at each write. The first two signed increments computed by the registered face recurrence are

| Launch → receiver | Shared face areas | Write one | Write two |
| --- | --- | ---: | ---: |
| a → e | 2 | −1/18 | −11/162 |
| d → b | 1 | −1/9 | −10/81 |
| a → b | none | 0 | −1/54 |
| d → e | none | 0 | −1/54 |

For an outward link \(f\), the increment equals \(H_n f/3\) with \(H_n\) the magnetic response in [the seven-site test](seven_light.md). Independent first-order updates on the eleven static settings verify the table. Rounding each signed reading to a millionth contributes at most two millionths to a difference of increments. Threshold \(1/108\) separates every displayed nonzero reading from zero. These are calculations under a specified detector resolution.

2. In the separate magnetic test cover every enrolled slot at all eleven holders. The first nonzero block falls in the same four windows. The determinant filter is unnecessary. Independent sparse first-order updates check all 121 first hits, including self hits.

## A sharp bound with independent delays

Read \(u=\sqrt{(1+1/\sqrt5)/2}\), \(v=\sqrt{(1-1/\sqrt5)/2}\), \(\varphi=(1+\sqrt5)/2\). In the listed order let \(s=0,1,2,3,4,5,6,1,2,4,5\), \(p=s\bmod 2\), and let \(z\) mark the four children. The standard is
\[
 (su,\ [p+(2p-1)z\varphi]v,\ zv).
\]
Both end-port banks independently give its Gram matrix on the ten displacements. The field update receives none of these distances.

Suppose the timing windows record a common speed with independent stationary launch and receiver lags. Even with continuous dates inside the windows the measured orders give \(T_{ae}<T_{ab}\) and \(T_{db}<T_{de}\). Summing cancels all four lags. The axial components alone require the first two distances to sum to at least \(6u\). Each of the other two is at most \(L=\sqrt3\,\varphi u\), even moving each launch or readout independently anywhere along its branch. Convexity reduces each maximum to the four endpoint choices. The discrepancy is \(6u-2L>0.33597\). Any additional per-route range error bound must exceed
\[
 \epsilon_*=(3u-L)/2=0.08399450409\ldots .
\]

At the four child positions this is the infimum. For any sufficiently small positive excess choose \(\epsilon>\epsilon_*\). Reduce both prompt ranges by \(\epsilon\), increase both delayed ranges by \(\epsilon\), divide by five and add endpoint lags. Give a and e lag \(k=[1-(4u-\epsilon_*)/5]/2\), b and d lag \(k+u/5\). The first dates become \(1-(\epsilon-\epsilon_*)/5\), the others \(1+(\epsilon-\epsilon_*)/5\). Every three-entry subset of this rectangle admits positive stationary lags without range error.

## What the test leaves open

The seven unbranched positions alone admit constant-speed dates \(0.23r+h_i+h_j\), with \(h_X=h_Y=0.43\) and other lags 0.01. On all eleven sites add lags \(5/12\) at X,Y,b,d and \(1/12\) elsewhere to the function
\[
 r/120+
 \begin{cases}0&r\le2\\2/3&2<r\le5\\2&r>5.\end{cases}
\]
Every signed-block onset lies inside its bin with margin above 0.124 writes. Interpolating the sampled distances gives a continuous strictly increasing alternative. These witnesses establish compatibility, with no inference that either delay law describes physical propagation. An independent range clock needs a signal whose endpoint responses and travel law have been calibrated apart from the shared faces.

## Replay from reverse-engineering-reality

~~~sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
.venv/bin/python -B -W error -m "$m.rail_light" | cmp - "$k/rail_light.json"
.venv/bin/python -B -W error -m pytest -q --import-mode=importlib "$k/test_rail_light.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/RailLight.lean")
~~~
