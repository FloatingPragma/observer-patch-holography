# Which colour partner arrives with the moving triplet?

**OW-22 remains Open.** On the native retained-SWAP route, a triplet moving up to four seams keeps its entire colour correlation with the home observer. Every complete decoder of the vacated material into a conjugate qutrit gives Bell fidelity \(1/9\) with the arriving triplet. The finite OPH Gauss construction requires fidelity 1 with that link end on its displaced single-block branch. A supplied entangled link and a local exchange produce that signature in the same receiver. The test rules out this particular dressing of the released source. A static linear inter-charge potential and a tension near 1 GeV/fm remain open. [Complete calculated distributions](results.json) · [Frozen local design](DESIGN.md) · [Official criterion](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#L126)

**Scope**: Exact finite Born laws on the specified simulated source, route and instruments. The historical two-seed counts illustrate the precision of these probabilities. They yield no independent physical measurement. [Original source and counts](../../stock_transport/README.md) · [Submission guidelines §7.40](../../../../../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#740-do-not-present-draws-from-a-computed-law-as-measurements)

## The theorem and its test

The finite OPH construction puts a triplet \(M\) and a static dual reference \(H\) into its normalized initial vector \(A\). After the charged matter moves onto an occupied link, its normalized vector \(B\) pairs \(M\) with the far dual link end \(L\) and \(H\) with the near link end. Each pairing is \(\Phi=\sum_{i=0}^2|i,i\rangle/\sqrt3\). Thus \(B\) predicts \(F_{ML}=1\) and \(F_{MH}=1/9\). A joint \(U,\bar U\) change of frame on a linked pair preserves its local agreement in every matched basis. The source, the link representation and the hopping operator are hypotheses of that construction. A positive link cost is another input. [Finite local Gauss theorem and its explicit A and B branches](../../../../../../paper/tex_fragments/NATIVE_QUANTUM_GAUSS.tex)

The moving Mamenas–Visser source uses a sector-one marked qutrit, its home reference, and pure sector-zero blanks on route \(0,1,82,72,73\). At each offered seam the observer retains the actual sharp SWAP output, records its sign and both sectors, and services the returned pair at the posted setting. Arrival of either sign leaves the whole internal qutrit at the next address. Each sign with arrival has probability \(1/4\). A first stay ends that run in the recorded denominator. The take-up per original start is \(1/2,1/4,1/8,1/16\) at the four destinations. The independent fresh-stock version gives zero arrivals there. [Transfer lemma and four-basis detector](../../stock_transport/Transport.lean) · [Full original instrument](../../stock_transport/README.md)

At each stop the receiver, home observer and proposed link observer read their three output labels in each of four qutrit bases. For either partner the four same-label probabilities sum to \(1+3F\). The receiver frame follows the public signs. The tested native link register is the last vacated blank. To check the finite Gauss signature with the same detector, each seam in two control arms receives an additional entangled qutrit pair with one end at each station. Exchanging the traveller's internal code with the departure end leaves the arriving triplet paired with the waiting far end. Leaving this exchange idle tests whether merely provisioning entangled stocks changes the reading. [Formation and three-party detector](./__main__.py) · [Full five-register check with the six-level native SWAP](test_gauss_link.py)

| Instrument on arrival | Fidelity with home | Fidelity with proposed link |
| --- | ---: | ---: |
| Native release and vacated blank | 1 | 1/9 |
| Supplied link pair, exchange idle | 1 | 1/9 |
| Same supplied link pair, exchange active | 1/9 | 1 |

## What any decoder of the vacated stocks can recover

On every successful sign word the moving triplet and home reference form a pure Bell pair in their registered frames. A pure marginal factors from every remaining register. Acting on the vacated registers, even collectively and with the public word, can therefore produce only a product of the tracial marked marginal and the decoded link. The Bell overlap with such a product is exactly \(1/9\). The statement covers any reached separation on this transport protocol. [Finite transfer identity](../../stock_transport/Transport.lean)

There is a quantitative test when only a lower bound \(f\) on the home fidelity is available. Let \(P\) project onto \(\Phi_{MH}\) and \(Q\) onto \(\Phi_{ML}\), tensored with the identities on other factors. The two normalized Bell embeddings have cross Gram matrix \(I/3\), giving \(QPQ=Q/9\). A unit vector in the range of \(Q\) has component norms \(1/3,\sqrt{8/9}\) along \(P\) and its complement. Cauchy–Schwarz on these components gives the following upper bound, decreasing for \(f\geq1/9\).

\[
 F_{ML}\ \leq\left(\frac{\sqrt f}{3}+
                     \sqrt{\frac89}\sqrt{1-f}\right)^2 .
\]

Purification includes mixed inputs and auxiliary registers. A trace-preserving decoder on the trail preserves the marked/home marginal, so the bound applies to its output as well. Conditional selection of an additional rare decoding outcome would require its own success denominator. At four hops the archived original counts give \(f\ge0.99998004\) and \(F_{ML}<0.113935\) for each simulated seed at the archive's simultaneous 99% counting precision. At one hop both upper bounds are below \(0.112106\). The exact link fidelity 1 required by \(B\) lies outside all eight numerical bounds. [Machine-checked overlap identity](LinkPairing.lean) · [Original sign and detector counts](../../stock_transport/results.json) · [Bounds recomputed from complete same-label counts](results.json)

## A wait at fixed separation

After arrival, the receiving observer applies its own registered active seam turn \(U\) at 0, 1, 3 or 7 further local bookings. The home observer remains shielded. The link read uses the corresponding conjugate action in its enrolled frame. Each listed time gives the same results at all four separations.

| Completed receiver bookings | Native fidelity with home | Native fidelity with vacated blank | Supplied Gauss link fidelity with far end |
| ---: | ---: | ---: | ---: |
| 0 | 1 | 1/9 | 1 |
| 1 | 0.926705 | 1/9 | 1 |
| 3 | 0.474078 | 1/9 | 1 |
| 7 | 0.018789 | 1/9 | 1 |

Indeed the native home reading per original start factors as \(2^{-d}|\mathrm{tr}(U^n)|^2/9\). The finite angle theorem gives the same turn angle on every registered internal seam of the held triplet. All 36 cross ratios formed from two distinct distances and two distinct recorded waits equal one. This follows from the measured observable's factorization and explains why an exponentially rarer arrival cannot supply a separation-dependent static energy here. The assay measures a colour correlation on one travelling route. A Wilson-loop comparison would require a gauge-invariant two-path instrument. A physical string tension would additionally require the relaxed work of the charged pair and independent length and energy standards. [Seam-angle theorem](../../../SPEC.md#time-read-from-local-seam-completions) · [Cross-ratio and native matrix checks](test_gauss_link.py) · [Earlier static phase and path-length controls](../README.md)

## Reproduction

The replay uses the candidate and formation Kraus matrices, the federation incidence, NumPy, SciPy, the shared JSON replay utility and the archived transport counts. The tests share the public carrier coordinate table. They independently implement the full one-edge five-register experiment, rederive the four holding responses, check every distance/time ratio, and propagate the original success counts. Formal G1 and an OpenWave cell request would require a prospective upstream task. This local design was written with the earlier transport outcome known. [Design and choice ledger](DESIGN.md) · [Precalculation local hash](DESIGN.sha256)

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.gauss_link --check
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_22/gauss_link
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_22/gauss_link/LinkPairing.lean)
~~~
