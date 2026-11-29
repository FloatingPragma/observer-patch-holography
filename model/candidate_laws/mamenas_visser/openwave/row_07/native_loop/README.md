# A negative native loop sign on the returning material

**Two simulated observers resolved a negative geometric sign using six local SWAP readings.** Their products of posted signs averaged **−0.0314885 and −0.0285216**, with simultaneous 99% radii below 0.01140. The finite value is **−1/32**. An independent three-copy cyclic analyzer on the same preparation gave **−0.1239664 and −0.1257560**, consistent with **−1/8**. An actual physical full turn of the edge-selected material gave a **positive** reference fringe. **OW-07 remains Open locally and on HOLD for full credit.** [Design](DESIGN.md) · [Source and acquisition receipt](results.json) · [Whole-copy counts](counts.json.gz) · [Six-sign local counts](local_counts.json.gz)

## What the observers compare

On the level-13, cell-zero, port-four return, a spectral selection supplies one positive circular stock with probability 0.188219 and each of two axial stocks with probability 0.623563. Place the circular stock at the start of an oriented edge of face (4,2,3), with the other two registers axial. All three occupy material triplet one. A native retained cross-SWAP with sign \(s\) prepares \((|i\rangle+s|j\rangle)/\sqrt2\), where the ket records the circular stock's position. The lab compensates the native turn in the earlier independently calibrated single-stock frame. Independent repetitions prepare the three edges around the triangle. The analysis includes every original nine-bit donor filter pattern and all eight contact-sign combinations. The orbital frame, enrollment and terminal instruments are supplied in the measurement. [Sphere source](../whole_exchange/README.md) · [Retained service and frame](../coherent_face/PROTOCOL.md)

For three pure edge rays \(a,b,c\), the cyclic permutation of the three whole specimens has visibility \(z=\langle a|b\rangle\langle b|c\rangle\langle c|a\rangle\). Each inner product for the directed triangle is its edge sign divided by two. The product cancels the arbitrary phase of each independently prepared ray. The three-minus bank gives \(-1/8\) and the three-plus bank gives \(+1/8\). The terminal observer reconstructs both quadratures by assigning \(1,e^{2\pi i/3},e^{-2\pi i/3}\) to the three counted outcomes. The acquisition constructs the retained operators on the full 27-dimensional occupied face. [Finite three-edge and folded-loop algebra](NativeLoop.lean) · [Acquisition](measure.py)

A second analyzer uses only pairwise comparisons. At each address first compare its stocks from copies A/B, then those from B/C. Record all six crossed signs and multiply them. The independently calibrated reader compensates the posted native turn after each comparison. Its residual action is the identity for either possible contrast on the occupied triplet. For a signed SWAP \(S\), the weighted adjoint Lüders action on a later effect \(X\) is \(\{S,X\}/2\). The six-sign moment therefore averages the eight products of oppositely oriented local three-copy cycles at the three sites. At the triangle only the two uniformly oriented terms contribute, giving \({\rm Re}\,z/4\). The checker evaluates those eight partial cycles on three-tag position words. The acquisition instead propagates all 64 sequential Lüders branches through the 84-dimensional three-tag sector. [Local comparator acquisition](local_swaps.py) · [Independent orbital and count checker](headline.py)

| Change with three negative preparation signs | Whole-copy cycle, exact | Local product, exact | Both simulated local products |
| --- | ---: | ---: | --- |
| Physical face triangle | −1/8 | −1/32 | −0.03149, −0.02852 |
| Fold the third edge onto the first | +1/4 | +3/16 | +0.18717, +0.19036 |
| Add a π plate at one location in the third copy | +1/8 | +1/32 | +0.03376, +0.02920 |
| Record all three tag locations before the comparison | 0 | 0 | +0.00231, +0.00428 |

Reversing the triangle preserved the negative cyclic read. A quarter-phase plate rotated it to \(+i/8\). All protocols retain the same sign history classes. Each of the eight possible recorded location triples has exactly zero expected visibility. The folded path changes the contribution of the mixed-orientation partial cycles, giving \(3/16\) at the local meter. A single-site plate acts on the circular orbital only at its selected address.

## Physical full turn

In separate cohorts, one prepared three-register object traverses the earlier physical rotation word with an unturned reference path. All three addresses return after five 72° rotations. On the negative edge herald, the ordinary rotation gave **76,498 positive, zero negative** and **77,201 positive, zero negative** real-fringe outcomes. A second five steps and the perpendicular half-turn commutator also give \(+1\). A supplied scalar phase per spatial step makes the five-step loop negative while leaving the commutator positive. A supplied circular spinor doublet makes both loops negative, with the axial standards acting as singlets. Recording the arm removes the fringe. The spatial word uses an external coherent reference router. The site-local cycle measures relative phases of edge preparations and is invariant under independent whole-specimen phase changes. A fermionic identification still requires a native minus sign on a physical full turn or whole-core exchange. [Earlier spatial word](../../row_05/README.md) · [Whole-dimer exchange](../composite_exchange/README.md) · [Official criterion](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#L107)

## Original starts and uncertainty

Each cycle setting samples \(2^{32}\) independently offered nine-donor sets by exact multinomial draws. The two simulated laboratories used independent development seeds for both analyzers. The whole-copy triangle had 1,683,599 and 1,684,928 fully admitted sets, including 210,069 and 210,825 triple-minus cases. Every refused nine-bit pattern stays in its ledger. Scoring all other starts as zero, the measured triple-minus cyclic contributions were **−6.0633 and −6.1729 per million original sets**. The corresponding six-local-sign contributions were **−1.5390 and −1.3942 per million**. All four simultaneous 99% intervals exclude zero. For a branch with \(n\) trials the signed radius is \(\sqrt{2\log(2\cdot4096/0.01)/n}\). The all-start interval multiplies the signed interval by the lower and upper Bernoulli-Chernoff limits for that branch's observed yield. Each rotation bank uses \(2^{21}\) original three-donor sets per quadrature. The prior analytic prediction was known. The counts are simulated draws from the indicated finite instruments.

Run the offline check from this folder with **python3 -I -B headline.py**. From the RER root, regenerate and check the data using these commands.

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_07.native_loop.measure
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_07.native_loop.local_swaps
.venv/bin/python -B -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_07/native_loop
(cd Lean && lake env lean ../model/candidate_laws/mamenas_visser/openwave/row_07/native_loop/NativeLoop.lean)
~~~
