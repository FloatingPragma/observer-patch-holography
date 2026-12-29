# Two local clocks choose the six-grant source

In the earlier [four-page experiment](../../README.md) the operator specified how often the two source preparations should match. Here the operator supplies a pulse train. Every ticket sent from observer W (ending 364125) to its neighbour P (364126) sets up a fresh specimen. W reads the parity of its receipt count when it pays. P reads the parity of its own count when that ticket arrives. At each of the two specimen sites the same loading device uses its bit to choose three direct grants or three grants via the donor. All **146 specimens** receive six grants. A remote observer reads both original bits on its first paired-page receipt.

We used the already identified [vacancy-control neighbour](../../PRICES.md) and all its outward tickets during the window. W receives 48 individual grants over the course of each driver run. Give P one additional grant after the train, then repeat on a fresh copy with P's grant before the train. Both schedules end with identical balances, ready doors, receipt counts and issue counts at every driver station. The order of its recorded encounters differs. The driver and the target are separate copies of the ordinary law. The test apparatus connects them and funds each target report.

| Collar and W grant window | Delivered counts 00, 01, 10, 11, peer funded late | Same counts, peer funded early | Relative entropy, late against early (nats) |
|---|---|---|---:|
| 3, grants 1–24 | 4, 3, 4, 6 | 4, 6, 3, 4 | 0.088475141 |
| 5, grants 1–24 | 5, 3, 3, 6 | 5, 4, 3, 5 | 0.013581360 |
| 3, grants 25–48 | 2, 3, 6, 8 | 7, 4, 4, 4 | 0.242599786 |
| 5, grants 25–48 | 7, 5, 4, 4 | 6, 4, 4, 6 | 0.028645604 |

**What the distant observer can distinguish.** Assign equal weight to every positively identified W-to-P ticket in its window. Let $p$ and $q$ be the resulting distributions of reported pairs for the late and early grants. For the local score $L_{ij}=\ln(p_{ij}/q_{ij})$, the signed comparison $L_{00}+L_{11}-L_{01}-L_{10}$ is the log of an odds ratio. Its exponential in the four rows above is respectively **9/4, 8/5, 32/63 and 28/45**. Every sum of separate site scores has zero signed comparison. Its largest cell error must therefore be at least one quarter of the absolute log odds ratio. Both later windows reverse the sign. The sign measured in the first window fails as a forecast for the continuation.

For any physical region from which the **same measurement** decodes these two distributions, data processing gives $D(\rho_{\rm late}\Vert\rho_{\rm early})\geq D(p\Vert q)$. The table gives exact finite-cohort lower bounds up to the displayed rounding. The control uses the actual early-grant reports as the reference. Crossing all the W bits with all the P bits is a separate arithmetic control that preserves the individual frequencies and removes their dependence.

The detector parities, their wiring to repeatable source preparations, the feedback funding, the two collars and the grant windows are supplied. These counts describe one finite series per preparation. Extrapolating a stochastic law for an astronomer's region requires a physical sampling measure. Identifying the same proper ball, its ordinary stress and independent area response, then predicting excess motion and lensing, remain open for OW-19.

Run `python3 -ISB read.py` to follow the tickets, recover both source distributions and check the reported pages. Run `python3 -IB acquire.py` with the simulator prerequisites to repeat all drives, real specimen loads, endpoint controls and both held windows. [Native receipts](books.json.gz)
