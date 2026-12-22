# Independent review of the three-guide potential

**The unit-source coefficient and the reported finite drops are correct for the joint three-guide address.** Bare federation edges give pairwise native-hop distances of (9, 11, 11), (15, 8, 23) and (27, 27, 22) between the three source stations. The particle preparation contains three retained tags. The equal axis menu, three disjoint routes, synchronized positions, Euclidean product metric, coincidence readback and absorbing terminals are supplied. A link to the field of a single elementary emitter on the intact federation remains open. [Apparatus](apparatus.py) · [Original single-emitter audit](../far_field_audit/README.md)

For each order of unlike tags, I applied the two sharp projectors to the six-level product input and obtained four sign/destination probabilities of \(1/4\). An oriented axis moves with probability \(D=1/12\). The variance per axis per appointment is \(2D\). In three dimensions the killed walk has \(I-P=D L\) on interior product sites. Its infinite-lattice Fourier symbol begins at \(D|k|^2\), giving leading potential \(1/(4\pi D|x|)\). Killing at the finite boundary changes the actual voltage differences. The finite Green theorem and the infinite-lattice approximation have different domains. [Primary finite calculations](apparatus.py) · [Lawler and Limic, Theorem 4.3.1](https://www.math.uchicago.edu/~lawler/srwbook.pdf#page=82)

Condition on a first visit before absorption. Starting from that receiver, each visit is followed by escape before returning with probability \(e\). A hold at the first appointment already counts as a return. The renewal mean is \(1/e\), hence expected visits per injection are \(H/e\). The primary large banks draw binomial counts from calculated \(H,e\) and the calibrated clock response. I independently integrated the product of one-dimensional Dirichlet heat kernels, \(G(x,y)=D^{-1}\int_0^\infty\prod_j[\exp(-tL_1)]_{x_jy_j}\,dt\), for every source/receiver and receiver/receiver pair, including the parked-guide control. All 72 entries agree with the recorded values within \(1.7\times10^{-12}\). The 224 raw binomial banks reproduce every derived interval endpoint to \(5\times10^{-13}\). The movement-calibration inputs in the reviewed source come directly from the two ordered native transfers. [Raw banks](results.json) · [Finite renewal implications](VisitPotential.lean)

I ran a separate far-trajectory experiment at the last radius of every three-dimensional ray. Each board had 8,192 central releases and 8,192 starts at each of its three far receivers. The sampler draws conditional nearest-neighbour movements directly and preserves the initial hold at a receiver. Removing subsequent idle offers preserves the order of first arrival and absorption. The simulation reads the primary receipt after all counts are generated. Every source launch reached a boundary and every receiver launch ended in a return or escape. [Independent sampler](review_trajectories.py) · [Seeds, complements and intervals](review_trajectories.json)

| Cells | Axis, face, body first hits out of 8,192 each | Corresponding escapes before a repeat |
| ---: | --- | --- |
| 20 | 322, 227, 176 | 2,689, 2,754, 2,752 |
| 80 | 123, 63, 54 | 2,720, 2,754, 2,659 |
| 320 | 54, 42, 22 | 2,732, 2,649, 2,726 |

All 18 finite probabilities lie inside the 99% simultaneous exact-binomial intervals. These far trajectories test the event mechanism at modest precision. The 320-cell body diagonal, for example, gives a first-hit interval of **[0.00113, 0.00528]**. The sub-percent comparisons come from the finite equations. On that board all twelve primary direct-drop intervals lie inside the 5% band. Six of twelve Ramsey intervals do, and all twelve Ramsey intervals include the continuum ratio one. On 20 cells the axial 3-to-6 finite drop is 6.92% above the continuum prediction. Locking the third coordinate gives axial ratios from 8.43 to 55.30. [Drop comparisons](README.md) · [Every observer result](results.json)

I reproduced the primary receipt, ran all three packet tests and checked the Lean proof. The native candidate, carrier builder and three federation arrays match project commit `6bf94c39e82f255cdcab6e01a8593a3ba70c69d3`. The primary receipt SHA-256 is `bc01b133881344bcd91e3ab0a32fe9151b46ee0f2a563803cb49079d636e2e28`. The reproduced far-trajectory receipt is `20cb2afa04986e286c21cbe97ad6cb37a72874b5efaac72ff446f82cc4922eb6`.

From the reverse-engineering-reality root, the independent reproduction command is

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error model/candidate_laws/mamenas_visser/openwave/row_20/three_guides/review_trajectories.py --check
~~~

Signed 2026-11-29 by the independent exact-measurement reviewer, Codex.
