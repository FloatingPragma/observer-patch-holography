# What can one stored grant do to the light received outside?

At bounded Level 202, observer 8 emitted 32 units. Thirty-one escaped through numbered outlets. Moving one stored grant from observer 0 to observer 3 changed exactly one detection, from observer 884’s door 1 to observer 1424’s door 2. Both placements had the same measured source strength in grants. With 512 emitted units, 511 escaped and **every exterior count agreed** between those placements. [Forecast frozen before the source-first exposures](forecast.json) · [Held local books](held.json.gz)

The source is a local resident that a buyer can test. The otherwise filled screen has two empty homes. A single grant placed at either home stays there and makes no outgoing payment. A second grant there produces an issue on the buyer's own book. On a fresh empty copy the first grant instead fills the home. We tested both sites with the same instrument, then compared where a separate probe buyer's grants ended. Working observers identified peer payments from their receipts. A grant reaching the common collector was counted at its final working payer and numbered door. This setup calibrates stored work and emitted fluence. A mass standard and a physical bearing would require independent measurements. [Preparation](PLAN.md) · [Acquisition](acquire.py)

### One count sets a bound at every brightness

Let $B$ be a fixed set of terminal readings, consisting of numbered exits or newly filled homes. Denote the probe counts on a treated and an empty opening by $P_S(B)$ and $P_0(B)$. On an independent copy let the entire blank probe batch clear first, then pay the one source grant at $S$. Its terminal reading is $e$. The held forecast, for every choice of $B$, is

$$P_S(B)-P_0(B)={\bf1}_{e\in B}-{\bf1}_{S\in B}.$$

The two orders pay exactly the same total at each named home. Least action gives the same final issue count there. Its fixed cyclic doors therefore give the same cumulative count on every numbered outlet. Working receipts then agree in count too, and local balance gives the same final occupancies. On the source-first copy the source itself contributed only a deposit at $S$. Subtracting the source records in the two orders gives the formula. This argument applies at any probe budget $N$ on a clearing fixed graph. More generally, a pulse of $q$ grants can shift at most $q$ of $N$ **terminal** readings into any chosen detector set. It can change many intermediate payments and their order. [Staged-funding and least-action proof](../../../retained_source/shell_balance/Balance.lean)

Thus a single retained grant can change a fraction of the emitted fluence by at most $1/N$ in this instrument. For comparisons between the two possible source homes, each exterior histogram equals the common blank exterior histogram plus either zero or the one numbered exit of its own reverse-order grant. The same $1/N$ bound holds for any set of exterior exits using the emitted count as denominator. A ratio among only detected probes needs its measured denominator. At one emitted unit neither source-first arm produced an exterior detection.

| Emitted at each buyer | Escaped on each of the 24 source-first exposures | Pairs of source positions with different exterior readings, out of 12 |
|---:|---:|---:|
| 1 | 0 | 0 |
| 8 | 7 | 0 |
| 32 | 31 | 3 |
| 128 | 127 | 0 |
| 512 | 511 | 0 |

All 120 forecasts passed, through complete Levels 2 and 3 and bounded Level 202, two opening seeds and two probe buyers per panel. The three changed 32-unit comparisons each moved exactly one of 31 exterior detections. At Level 2 it moved between observers 275 and 276. At Level 3 it moved between 1311 and 273. On bounded Level 202 the two numbered exits are given above.

The local histories retain more information than these final counts. The probe on the filled opening produced exactly the blank's complete tally at every payer and inlet **plus the reverse-order source grant's local tally**. On observer 8's split 512-unit exposure, its second funding came on its own record version 640. The two installments reproduced every local payment count while the order of entries differed on 3,399 books. The bound on fluence leaves time-resolved or continuous-source effects as separately testable readings. [Continuing source control](../source_cycle/order_entropy/region/recurrent/illumination/README.md) · [Independent signed-ticket reader](read.py)

Run `python3 -IBS forecast.py` and `python3 -IBS read.py`. In the native environment `python -IB acquire.py calibration` and `python -IB acquire.py held` repeat the two funding orders and verify their archives.
