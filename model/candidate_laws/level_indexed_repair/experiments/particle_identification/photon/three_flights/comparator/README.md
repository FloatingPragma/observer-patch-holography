# Calibrating flight times by an arrival coincidence

**Catcher 160 assigns the four original optical flights readings of 0, 1, 3 and 4 additional round trips on an independent reference.** It finds the setting at which the two final payers reach the same intake. Five reference stations report their first paid doors, which tell the observer how many round trips actually ran. All 32 choices of which stations turn give the same calibration by count. The physical opening includes the reference path, its side stations, a separately routed closing payment and the prescribed three issues at 1940. [Plan](PLAN.md) · [Bilateral receipts](books.json.gz)

## 2a and 2b · Measuring a time difference

1940 pays 1947, 2035 and 1943 in one visit. The first payment launches the fixed closer, the second launches the science flight and the third launches the adjustable reference. They arrive from 167, 417 and 1601, respectively. Along the reference, five pairs of occupied stations each have two possible door settings. One setting passes the unit forward. The other sends it to the side station and back before carrying on. Each working guide station starts with one resident, including the unused science paths and side stations on every source setting. No grants, withdrawals or further adjustments occur after launch. The basic reference path has 16 paid contacts. Adding any one turn gives 18. The closer uses 30. In all open exposures each side gate sees the expected first payer and either its forward payment or its side payment, with both tickets matched.

Compare two copies that differ only in 160's preference between payers delivering into the same intake. Read through the first receipt from 167. If the optical payment precedes the reference on both copies, it is early. If it follows on both, it is late. At a coincidence the two orders switch. These two arrivals both precede the first issue from the initially vacant catcher. This reads an agreement at the instrument's intake resolution. Look up the measured number of reference turns at this crossing.

| Optical preparation | Reference turns at coincidence | Coincident placements / all 32 |
|---|---:|---:|
| Sector 2, positive sense | 0 | 1 |
| Sector 2, negative sense | 1 | 5 |
| Sector 4, negative sense | 3 | 10 |
| Sector 4, positive sense | 4 | 5 |

The other reference settings give the correct side of the crossing on every exposure. With the original sector-2 positive source fixed, use every subset of four independent downstream route detours. These 16 controls give all five readings from 0 through 4. Leaving unused science paths vacant in a separate acquisition gives identical compact notebooks throughout. In particular, any pair of science detours agrees with each of the ten ways of placing two reference turns. No original sector gives that reading. The reference with all five turns is late for all twenty source and guide preparations. The [original paths and fixed-source controls](../README.md) keep the unmarked science payment and its common last payer.

## A credit count changes on the same apparatus

On one copy set all reference turns to direct. On a second copy enable only the first two. Leave the working holdings, source, closing route, optical route and catcher unchanged for each row. Observer 160 counts its receipts from the optical payment to the closing payment.

| Optical path | No reference turns | Two reference turns | Calibration by the reference crossing |
|---|---:|---:|---:|
| Sector 2, negative | 1 credit | 2 credits | 1 turn |
| Sector 4, positive | 1 credit | 1 credit | 4 turns |

The extra intervening receipt comes from the independently adjusted reference. Both priorities reproduce the table. Keeping either optical-to-close delay transferable while fitting a period in seconds per ordinary credit on each mounting gives incompatible periods when both rows must transfer. Even allowing a common additive mounting correction, the two timing equations differ by one two-turn-mounting period. The worst absolute discrepancy is at least half that period. The crossing procedure measures relative arrival delay by comparing the incoming flight to a controlled variation in another incoming flight.

## What would transfer this scale to elapsed time?

Suppose a separate duration experiment warrants three premises on these same records. The science–reference launch offset transfers across settings, each reference detour contributes an additive duration independent of the other settings, and arrival in the same intake places the two arrivals within a calibrated tolerance ε. Let $t_0$ denote the basic reference time in the chosen science-launch convention and let $d_1,\dots,d_5$ be the five additional durations. For a science time $t_k$ that coincided with every $k$-element subset $I$, the records and premises give

$$\left|t_k-t_0-\sum_{i\in I}d_i\right|\leq\varepsilon.$$

Average the signed differences over all those subsets. Each detour appears in a fraction $k/5$ of them. Therefore $|t_k-t_0-k\bar d|\leq\varepsilon$, with $\bar d$ the mean additional duration. The single-detour matches also give $|d_i-d_j|\leq 2\varepsilon$. This implication uses the observed equality for every placement. An independent duration for the mean detour and an intake uncertainty would express the calibrated flight differences on that clock. Conversion to speed requires a corresponding distance on the same flight.

## Controls and replay

Vacancy controls stop the optical payment, the adjustable reference, or both at their first jobs. 160 then records just the surviving members before its first closing receipt. When only the reference is stopped, 1601 still sends a later payment after 160 has paid it. The physical closing receipt excludes that feedback from the comparison. Station 1603 remains vacant or absorbs one return from 1606. The [independent reader](read.py) matches both ends of every payment, verifies the unique prefixes of all the active paths and recomputes the crossing from gate and catcher words with the source settings withheld from the decoder.

Run `python3 -IBS read.py` here to verify all 1,472 receipt books. Run `python -IB acquire.py` in the project environment for ordinary native service at both collar widths. Add `--sparse` to repeat the unused-guide holding control against the same books. The mounted apparatus and the comparative launches are supplied. This result calibrates a flight-time comparison for the optical preparations. An independently timed spatial survey, transverse field and electromagnetic response are further premises for OW-29 and a photon identification.
