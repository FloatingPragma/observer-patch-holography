# Source correlations and distance at fixed enrollment

Observers 1002002 and 1014048 can distinguish a change of source agreement. Their information distance falls from **2 to 1.622556 bits** when the probability of agreement rises from one half to three quarters. Their independently measured reciprocal half-return stays at **3 journal-range units**. Receiver 1014049 identifies both source bits by version two. At version seven, all 44 surveyed observers identify both bits. The information distance between any two of them is then zero, although their measured half-returns still range from one to six. [Four-arm measurements and per-version counts](level13-fixed-source-geometry.json)

## What an observer can learn about the source

We retained the same enrollment, ballots, native pulse settings and random draws on one Level 13 sphere. Two donor–compensator pairs carry orientation bits \(a,b\). In source order 00, 01, 10, 11, we used weights \((2,2,2,2)/8\) or \((3,1,1,3)/8\). Each bit's marginal remains fair. These weights are experimental preparations. The actual local journal supplies which source receipts a named observer has and the encoded loads at each of its versions. Given all four deterministic replays and the chosen weights, the entropies of the outcomes are exact. Other origins have identical preparations across the four arms. Conditioning on the named receiver and the fixed version makes those other journal entries constant for this experiment. [Registered preparations](../../thermal_probes/material/level13-source.json) · [Full source experiment](level13_fixed_source_geometry.py)

For observers whose source readings are \(X\) and \(Y\), we tested the variation of information

\[
d_{\rm info}(X,Y)=H(X\mid Y)+H(Y\mid X).
\]

At version zero the two donor stations each know their own bit. This gives \(d_{\rm info}=2h_2(P[a=b])\), where \(h_2\) is the binary entropy in bits. At version four, **321 of 460** independently ranged pairs change their information distance between the two portfolios. At version seven, each observer's record identifies the same source word and the resulting information distance vanishes on every pair. The independent tag launches were fixed at version zero. Their two-way timings are identical across all four source words. For example, the original donor pair still gives a half-return of three when its source records are fully equivalent. An assignment of distance using only this information statistic cannot predict the independent ranges, even with a nonlinear calibration. These results concern fluctuations due to this source on this fixed background. A different ensemble of uncontrolled origins or an independently measured field correlation would require its own calibration. [Receipt partitions and zero-distance witnesses](level13-fixed-source-geometry.json) · [Reciprocal range protocol](LEVEL13_STRAIN_RANGING.md)

## Which native clocks can see the source

We reran the original C++ preparation, settlement and acquisition on 7,456 Level 13 stations, retaining their full-sphere addresses, native mouth order and ballots. A halo of 70 native hops gives a closed dependency certificate at all 44 surveyed stations. The unaltered run reproduced every byte of their 48-byte archived observations. Four source preparations then gave seven acquired clocks at the same sites. Each retained its chart, commanded exposures and observed phase bits. Four terminal status codes changed between absence of a single stock and passive participation in a formed pair. Two passive partners, 1014051 and 1014240, changed their actual held-partner measurement fields. That control shows that the native material detectors at these sites respond to the source. [Verified clock and material channels](level13-fixed-source-geometry.json) · [Native acquisition driver](fixed_source_clocks.cpp) · [Terminal readout schema](../../coupled/row_schema.json)

For these four source preparations, the clock check has an exact reach beyond the 44-station survey. The sharp-contact replay follows every changed terminal load and every added or removed formation. A terminal grant can respond to those changes only through the sender's single stock, its formation partner or its sibling receiver's formation. Ballot competition within the four-sibling family and the pointed chart depend exclusively on fixed inputs. The union of the affected families contains **16 possible sender sites across the full sphere**. All 16 are in the certified native replay. No acquisition appeared or disappeared, and no acquired clock reading changed. For the remaining senders identical input records, settings and seeds imply identical clock outcomes directly. This statement covers the deposited terminal clock menu and these matched preparations. [Native grant and clock law](../../coupled/coupled_run.cpp) · [Sharp-contact closure](../../thermal_probes/material/level13_source.py)

The journal’s known-origin set, first-arrival version and supplying slot are also independent of the measured load. At each local update the known-origin sets determine which copies can be accepted. Induction proves that all four arms have the same route and appointment sequence under the same content-independent schedule. The source payloads are received faithfully. Any tag challenge using only these appointments shares this invariance, including a challenge launched later in the same recorded route. [Versioned journal kernel](../../runs/scheduled.cpp)

## An independent area measurement matters even with more clocks

Suppose a static spacetime completion fits the measured optical records and stationary clocks. Multiplying its spacetime metric by \(\Omega(x)^2\) preserves null paths and their coordinate arrival times. Keeping \(\Omega=1\) at all clock stations also preserves their elapsed proper times. For a concrete Euclidean tetrahedral fit, choose one small ball of radius \(r\) centered on the interior of a face and another of that radius strictly inside the tetrahedron. Choose both supports away from all stationary clock locations. With 44 stations, 45 disjoint candidate supports at each location guarantee a vacant choice. This is a mathematical comparison of admissible continuum assignments.

Let \(B=(1-|x-x_0|^2/r^2)_+^3\) on each ball and take

\[
\Omega^3=1+\sigma(B_{\rm face}-B_{\rm interior}/2),\qquad |\sigma|<1.
\]

The full ball integral of \(B\) is \(64\pi r^3/315\). Exactly half the face ball lies in the tetrahedron, so its total proper volume is identical for every \(\sigma\). Boundary area changes because its density is \(\Omega^2\). At \(\sigma=0\), the area derivative is \((2/3)\int_{\rm face}B\,dA=\pi r^2/6\). All stationary clock and optical readings stay fixed. Choosing opposite values of \(\sigma\) on the agreement and disagreement words, reversing their signs, or keeping \(\sigma=0\) gives different area responses for identical recorded source words and clocks. In a general smooth static region the interior weight is the ratio of the corresponding proper-volume integrals. This conditional construction does not assume that a single Euclidean fit describes all 44 observers. A free massive probe traversing the support, an independent material-area meter or a theorem fixing the conformal factor from independently measured premises would discriminate these assignments. [Exact bump moments](level13-fixed-source-geometry.json) · [Existing vertex and radial controls](README.md#two-proper-area-assignments-for-the-same-readings)

## Reproduction

From the RER checkout, place the registered Level 13 material manifest and shard zero in one directory. An existing native response table can be supplied with `--table PATH`. Otherwise the experiment rebuilds and verifies the registered table.

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.level13_fixed_source_geometry --cache /path/to/material --verify
```
