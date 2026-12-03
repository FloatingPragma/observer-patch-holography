# An exterior stock as a local phase probe

On each of the six graphs of Bernhard’s pre-electric Collider exchange apparatus, a boundary observer can distinguish two source preparations by sending a second stock and coherently testing its return. The source protocol selects the central station or a ring-three station. On the named Level 202 graph, the positive phase pointer clicked in 7,171,619 of 16,777,216 simulated trials for the central preparation and 7,147,374 for the ring-three preparation. Both arms count every outcome. The contrast is carried by short-range exchange. [Complete counts and probability enclosures](enclosure.json) · [Collider shell experiment](https://github.com/muellerberndt/large-defect-collider/blob/07cbee9e6e0e5c94cdf2b09d776673e2adf0bf70/science/COMPACT_ENCLOSURE.md)

## What a quiet shell can learn

In the released preparation a compact orbital has a down weak tag only on its own cell, exact exchange energy three and zero amplitude at every mouth. The compared sources occupy the center and the registered ring-three cell. On their common shell, comprising rings one and two, the reduced weak state is the pure upper-stock vacuum in either preparation at every free exposure. Every joint shell measurement therefore has the same probabilities, including measurements using a common held quantum reference. This statement concerns the shared shell. A local assay at the alternative ring-three source could read its tag directly.

The equality extends to adaptive protocols whose shell instruments leave the vacuum sector invariant on **every** branch. The first instrument acts on the common vacuum and reference. Given its outcome and any retained reference, the compact source factors from that branch and continues to acquire only its common phase under free exposure. Induct on the shared record to obtain identical probabilities for the entire transcript, including refusals. Actual emission into mobile modes changes this premise.

Some emissions remain exactly blind. On every shell cell the two independent compact orbitals can themselves host a probe. Each has energy three. The two hidden source choices are on other cells, and both source and probe vanish at every external mouth. Their hard-core product is an eigenstate of energy six. Linearity gives an **18-dimensional** shell probe space on each graph, including coherent superpositions with a held reference. Both a complete shell position reading and a phase comparison with a parked compact probe give identical source-conditioned distributions throughout free exposure. The verifier checks the two independent columns of each of the nine shell cells against the two-stock generator on the full graph. [Native cell registrations](source.py) · [Integer word identities](enclosure.py)

## A probe that can scatter

Let $f_i$ and $g_i$ be one-tag amplitudes at material port $i$. Two weak-lowering operations create the unnormalized word $C(f,g)_{ij}=f_i g_j+f_j g_i$ on distinct ports $i,j$. If the sources have disjoint support and norm one their product has norm one. The one- and two-tag exchange generators are the restrictions $H_1,H_2$ of the sum of $(I-S_{ij})/2$ over seams. For symmetric exchange weight $w_{ij}$, zero on a missing seam, direct substitution gives

$$
[H_2 C(f,g)-C(H_1f,g)-C(f,H_1g)]_{ij}=w_{ij}(f_i-f_j)(g_i-g_j).
$$

Seams moving just one tag produce the same term on both sides. A swap between two occupied sites leaves their word fixed. Its two independent-hopping contributions sum to the negative of the right-hand side. With $H_1 f=3f$, the interacting and independent-product amplitudes agree throughout free exposure exactly when every gradient product on the right vanishes on $g,H_1g,\ldots,H_1^{n-1}g$, where $n$ counts ports. Necessity follows by differentiating the evolution equation and sufficiency follows from Cayley–Hamilton. A constant probe amplitude even has zero contact correction on an overlapping source. The criterion concerns the propagation of the prepared product.

Prepare a single point probe at the **outside endpoint of the first registered cut**. Across all six full 552-port graphs, powers zero through three of its one-tag generator give zero contact on the central compact charge. Power four first reaches two gradient-bearing seams. The ring-three charge first produces such a term at power seven or thirteen, depending on the fixture. The time series of a continuous exchange can have a small nonzero tail at any positive time. The power measures the first derivative that changes, in exposure units.

## A stock-conserving local reader

The observer holds a down stock in an auxiliary register and a balanced two-path reference. In one reference path, swap the held stock into the initially upper boundary port $p$. The other path parks it. Evolve the material graph for exposure $t$, swap back on the active path, then read the reference interference. A transferred tag can be anywhere after propagation. Tracing every material port and the held register retains the failed returns in the normalization. The surviving path overlap is

$$
A_f(t)=e^{3it}\langle C(f,e_p)|e^{-itH_2}|C(f,e_p)\rangle.
$$

The factor $e^{3it}$ is the conjugate of the parked source’s free phase. Number conservation holds for the material stocks and held register together. A common local reference adjustment of $+3t$ gives the rotated overlap $B=e^{3it}A_f$. The two reference phases give positive probabilities $(1+\mathrm{Re}\,B)/2$ and $(1+\mathrm{Im}\,B)/2$. The port, control, phase convention and exposures are the same in both source arms. OPH supplies the held stock and the reference readout on the collider graphs.

On each graph the two local return amplitudes agree through order eight. The ninth moments of $2H_2-6I$ on the normalized stock pair are 70,545,388 inside and 70,545,392 outside. The single mobile tag gives 70,545,392 for $(2H_1)^9$. Consequently $A_{\rm in}-A_{\rm out}=i t^9/46448640 + O(t^{10})$. The finite-exposure calculation includes all higher orders.

On the named footprint 4293383343, port 0 at station 1431127785, the predicted positive imaginary-quadrature probability at exposure six lies in **[0.427375514097, 0.427375514104]** with the charge at station 1431127786 and **[0.425926825323, 0.425926825330]** with it at 1431127700. Across the six fixtures all measured inside-minus-outside differences are positive and resolved, from 0.00118297 to 0.00162358 (rounded outward). Giving the auxiliary tag its own independent one-tag exchange, while keeping the compact source’s energy, phase path and spatial reference fixed, removes the contact. This control gives $B=e^{3it}\langle e_p|e^{-itH_1}|e_p\rangle$ for both source positions. All six independent-control differences include zero within the shared precision. [All three exposures and the independent-control bands](enclosure.json)

## Numerical and counting precision

The 152,076 unordered two-stock words are the basis of the complete radius-five graph. Integer sparse powers give exact moments of $2H_2-12I$ through degree 64. Vertex degree is at most six and two-stock degree at most twelve, so $S=(H_2-6I)/6$ has spectrum in $[-1,1]$. The program expands the degree-160 Taylor polynomial of $e^{-6itx}$ in Chebyshev polynomials using $x^m=2^{-m}\sum_j {m\choose j}T_{|m-2j|}(x)$. It evaluates every term through degree 64 from exact rational moments. On each quadrature a rigorous uniform remainder is the sum of the absolute discarded Chebyshev coefficients plus $(6t)^{161}/161!$. This bound uses $|T_j(x)|\le1$ and the real-argument integral Taylor remainder. All reported probability brackets round outward to trillionths. An independent propagation on the complete graph reproduces both quadratures at both source addresses at exposures two, four and six on all six fixtures. [Cross-check of the two readers](test_scattering.py)

At exposure six each source, generator and fixture has its own PCG64 stream, initialized from the SHA-256 digest of its campaign address. Both ends of the rigorous probability bracket produce exactly the same decision on every simulated 32-bit pointer. Each arm retains the positive and negative outcomes. Under the independent-draw sampling model, the two-arm Hoeffding radius for all twelve signed differences is at most 0.000681115 at simultaneous 99% coverage, including the 32-bit grid. The campaigns test a commissioned coherent stock and a particular local reader on six fixed graphs. A gravitational interpretation would require an independently ranged, source-dependent acceleration or a theorem connecting these exchange readings to it.

```sh
python -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_26.compact_probe.enclosure --verify
```
