# Mass-blind search of level-202 contact clocks

**The single-contact spectrum excludes two cold neutral products on every active clock in the observed level-202 menu.** Among 643,584 distinct contact-sweep banks, 10,222 gateway bookings put one neutral quantum below the full charged drop. Of those, 6,439 join ports whose initial sector readings differ. Both observers verified that opening and then ran the selected one-quantum contact on two held charged donors. They recorded 8,389,579 balanced transfers in 16,777,216 cold starts and zero coincident lower charged lines and excited neutral lines. [Observer records and count banks](results.json.gz) · [Replay and calibration](measure.py)

## Enrollment and observer instruments

Read all 48 sweeps on the deposited 409-owner core. Check the identical endpoint sign words before counting each enclosed gateway once. Keep schedule entries for every gateway incident to the core, including its boundary. The held comparison runs 16 sweeps on a radius-five, 46-owner core around the frozen root-face-seven donor. Both use the aligned eight-shot protocol and its recorded first sector words. Initial sector labels remain fixed on each addressed stock through the preparation sweeps. The spectrum menu is every realized ordered port pair and negative count. It uses the same booked turn for the charged clock and its associated neutral clock. Neither enrollment nor clock choice uses target lepton masses. [Wide trajectory and audit](../long_slice/README.md) · [Frozen donor addresses](../level202_slice/README.md)

| Shared booking records | 409-owner core | Held 46-owner core |
| --- | ---: | ---: |
| Internal banks | 588,960 | 22,080 |
| Gateway banks | 31,248 | 1,296 |
| Gateway banks allowing a single neutral quantum energetically | 9,805 | 417 |
| Eligible gateway banks with opposite initial sector labels | 6,120 | 319 |
| Banks allowing two independently excited copies of the same neutral clock | 0 | 0 |

Two separately seeded banks read adjacent-rung phases using orthogonal Ramsey analyzers on the two sectors. Each has \(2^{26}\) shots per quadrature. Spherical symmetry reduces the realized active opposite-sector menu to eight classes, two angular relations with four nonzero contrast settings each. The smallest simultaneous 99% lower bound for \(2g_{\rm clear}-2g_{\rm marked}\) is **0.05326 radians per booked clock tick**. At the lowest-setting nonneighbor gateway $(8,10)$ with one negative out of eight, the union of the stations’ neutral gap intervals lies in $[0.25496,0.25679]$. The adjacent charged gap lies in $[0.22641,0.22836]$, giving a full charged drop of about $[0.45282,0.45672]$. This leaves budget for one neutral excitation at that contact. [Quadrature counts](results.json.gz)

For the cold graph, each station prepares copies of the two nominated donor stocks by replaying the turns specified by the donor’s actual public booking tape. It measures and retains all three parent-rung admission counts. The clear stock starts at its bottom line. On the same event each station reads the retained sign, charge location and both terminal clock lines. A transfer changes the marked-sector record by $-1$ at the source and $+1$ at the receiver. The turn uses the held reference booking, with a retained SWAP comparison of the delivered stocks. An independently seeded control prepares the clear stock at its first positive rung. It produces **4,193,557** transfers with positive clear-line readings, all accounted for by the recorded input excitation. [Full conditional and terminal counts](results.json.gz)

## Finite implication on the booked Mamenas–Visser contacts

For a booked contrast $s$, native label vectors $u,v$ in one triplet frame and $\theta=\pi/5$, the turn has phases $(-g,0,g)$ with

$$
g^2=\theta^2\left[\frac{s^2}{16}\,\lVert u+v\rVert^2
+\frac{s^4}{64}\,\lVert u\times v\rVert^2\right].
$$

The two vectors in the sum and cross-product terms are orthogonal. For distinct nonantipodal labels, write $x=\varphi$ in the clear frame and $x=1-\varphi$ in the marked frame. The squared vector length is $2+x$ and the dot product is $\sigma x$ for the same $\sigma\in\{-1,+1\}$ in both frames. Subtracting the two squared gaps in units of $\theta^2s^2/16$ gives $[2(1+\sigma)+s^2](2\varphi-1)>0$ when $s>0$. Identical labels have zero cross product and the larger clear-frame vector length gives the same strict ordering. Antipodal labels and zero contrast give zero gaps in both sectors. The largest marked drop on an active clock is $2g_{\rm marked}$. With two separate clear clocks of that same kind initially at ground, the cheapest double excitation costs $2g_{\rm clear}$.

There is also an exact exclusion of a changed charged rung and an excited initially cold clear rung on the tested fixed contact. The two endpoint turns are diagonal in their common rung basis. Either retained SWAP sign can superpose the two placements of the original rungs. Projection onto the sector locations and local clock lines reads the original charged and clear rungs in either placement. This explains the observed cold counts even where one neutral quantum would be affordable. It excludes all six permutations of the three candidate lines as explanations of native passive decay on this contact. The bound applies to two copies of the same neutral clock. A multi-contact or collective neutral construction needs its own common-energy, current and work calibration.

Run from the research checkout to check the compressed receipt byte for byte.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_11.seam_search.measure \
  '/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129/protocol.json'
```
