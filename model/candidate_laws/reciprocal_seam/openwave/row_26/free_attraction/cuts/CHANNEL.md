# An inverse-square energy increment from an extended optical channel

**The effect depends on how the receiving faces are prepared.** Between two large merged faces the field has a one-dimensional propagation channel. In the heavy-end limit the vacuum uses less energy when the gap shortens. The difference between adjacent lengths approaches \(\pi\sqrt2/[24R(R+1)]\) in the [conserved energy convention](VACUUM.md). On the finite spheres the two ends still respond, and the energy differences vary substantially with their size. The experiment assigns no dynamics that would let the ends accelerate.

[Chart and range test](channel.py) · [Every prepared width and range](channel.json) · [Finite Lean identities](Channel.lean) · [Common setup and replay](README.md)

## Measure a distance with the released step

Use the complete Level 2, 3 and 4 wirings at seed 2026120113. The receipt gives the archive digests. Place neutral upper singles everywhere. Begin with every reciprocal gateway available. Choose the first pentagon in the full face chart. Group faces by their least number of face crossings from that pole. With \(K=2^{\rm level}\), merge the first \(K+1\) layers as one cap and all layers from \(2K\) through \(3K\) as the other. The intervening \(K-1\) layers form successive belts. Each belt merges into a single face.

To realize a merged region, withhold exactly the seams of a breadth-first spanning tree in its dual graph. This matters because closing a full loop of dual edges could disconnect the owners. The replay checks that every owner remains connected and the registered corner areas add correctly. In each arm the offers are prepared and sealed before release. These are selected offer patterns on the archived wirings. Their prevalence in the released sample is unknown.

Each belt has measured area \(5K\). Each adjacent pair of regions shares \(10K\) seams. The chart initially has \(K+1\) regions. Independently join more belts to either cap by closing one further seam between the adjacent regions at each step. The remaining channel has \(R+1\) faces with indices \(0,\ldots,R\). Call the numbers of added belts \(a,b\), with \(R=K-a-b\). In units of \(5K\) the area readings are
\[
 (K/2+1/2+a,\ \underbrace{1,\ldots,1}_{R-1},\ K/2+1/2+b).
\]
The measured stiffness \(C_f^TC_f\) in the same units is twice the path Laplacian. The replay constructs these matrices twice, from the resulting c2 chart and from this path formula.

Prepare a unit electric circulation around the first cap, with comparison copies carrying the opposite circulation. Listen at a named seam on the last cap. The field in face coordinates evolves by the measured nearest-neighbour rule. On a fresh interior belt the one-step signal is the incoming signal multiplied by \(h^2\cdot2=2/9\). The far seam therefore responds first on the receiving observer's record \(R-1\), at magnitude \((2/9)^{R-1}\). The [Lean proof](Channel.lean) checks the recurrence implication. Reversing the circulation reverses the measured response. The replay verifies enough productive records for every participant using the distance from owner 0 to its farthest peer.

| Level | Tagged seam at launch | Receiver | First record | Magnitude |
|---:|---|---|---:|---:|
| 2 | 82–313 | 89–91 | 1 | \(2/9\) |
| 3 | 329–331 | 358–1225 | 3 | \(8/729\) |
| 4 | 1313–1315 | 1426–4897 | 3 | \(8/729\) |
| 4 | 1282–4993 | 1409–1411 | 13 | \(8192/2541865828329\) |

The last mark is only about \(3.22\times10^{-9}\) charge thirds. The table uses the first nonzero predicted reading. No finite-shot detectability at that level is claimed. \(R\) is an operational range in this channel under c3 and c6. A bulk proper length is a separate premise.

## A four-copy comparison cancels the end calibrations

Measure \(H(a,b)\), the c5 energy in action units, on the quieter copies without a mark. Local second moments determine this reading by the [stationarity identity](VACUUM.md#reconstruct-the-conserved-quantity-locally). The channel replay predicts the reading from the measured stiffness and areas. It uses direct finite spectral sums. Separate simulated count banks for the same observable are available in the [two-cut study](counts.json).

Compare four enrollments, reopening one contact on the left, right or both, relative to a symmetric pair of caps,
\[
 D(R)=H(a,b)+H(a-1,b-1)-H(a-1,b)-H(a,b-1).
\]
The common energy per belt and **any independent functions of the two cap sizes** cancel. If the remaining energy were \(-c/R\), the comparison would be \(-2c/[R(R+1)(R+2)]\). This provides a sensitive check on the power law without choosing an energy zero.

| Level | \(R\) | \(D(R)\) | Coefficient inferred under a reciprocal energy |
|---:|---:|---:|---:|
| 2 | 2 | −0.00121579 | 0.0145895 |
| 3 | 2 | −0.00351426 | 0.0421712 |
| 4 | 2 | −0.00611910 | 0.0734292 |
| 4 | 4 | −0.00074992 | 0.0449953 |
| 4 | 8 | −0.00005718 | 0.0205859 |
| 4 | 14 | −0.00000361 | 0.0060715 |

All eleven finite comparisons are negative. At fixed measured range the ends still affect the coefficient. Thus these finite chambers do not exhibit a common inverse-square strength.

## A separately specified limit

Continue the measured path family algebraically. First take \(K\to\infty\) at **fixed** \(R\). The two end entries of the inverse square root of the area matrix tend to zero. The normalized stiffness therefore approaches a Dirichlet path on the \(R-1\) interior faces plus two zero modes. The trace of the positive square root is continuous there. This limit treats both caps as arbitrarily heavy in the optical equation. It makes no claim about their material mass. The continuation keeps the path formula verified at the three levels. It does not assert this wiring occurs naturally at a higher level.

For the Dirichlet path the sine modes give \(w(k)=8\sin^2(k/2)\) at \(k=j\pi/R\) for \(1\le j<R\). Let \(f(k)=\tfrac12\sqrt{w(k)(1-w(k)/36)}\). Subtract the infinite-channel density and the endpoint term,
\[
 U(R)=\sum_{j=1}^{R-1}f(j\pi/R)-\frac R\pi\int_0^\pi f(k)\,dk+\frac{f(\pi)}2.
\]
On this closed interval \(f(k)=\sqrt2\sin(k/2)\sqrt{1-2\sin^2(k/2)/9}\) is smooth. Thus \(f(0)=0\), \(f'(0)=\sqrt2/2\) and \(f'(\pi)=0\). Euler–Maclaurin gives
\[
 U(R)=\frac{\pi}{12R}[f'(\pi)-f'(0)]+O(R^{-3})
 =-\frac{\pi\sqrt2}{24R}+O(R^{-3}).
\]
The gain from shortening \(R+1\) to \(R\) has leading term \(\pi\sqrt2/[24R(R+1)]\). [Lean](Channel.lean) checks the sign convention, the finite residual bound and the four-arm subtraction. The limit and Euler–Maclaurin calculation above are analytic. No energy differences were used to set the coefficient.

| \(R\) | \(-RU(R)\) | \(R(R+1)[U(R+1)-U(R)]\) |
|---:|---:|---:|
| 4 | 0.18592548 | 0.18709676 |
| 16 | 0.18516973 | 0.18526044 |
| 64 | 0.18512322 | 0.18512927 |
| 256 | 0.18512032 | 0.18512070 |
| Predicted limit | 0.18512012 | 0.18512012 |

The inverse-square reading belongs to the energy of this optical channel. The c5 vacuum, the selected enrollment, the cross-chart energy convention and the heavy-end limit enter explicitly. There is no force transducer or free release of an end in the chart comparison. A gravitational interpretation would require the model to relate such geometry to a weighed source and to predict released ranges for independent probes with the same strength. Local [single-seam changes](VACUUM.md) already give a different power in the regular two-dimensional limit.
