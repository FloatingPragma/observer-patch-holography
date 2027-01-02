# A sixth of a turn per grant saved on seven preparations

**2a and 2b · OW-02, OW-03, OW-30.** On one complete Level 0 opening, observer 32 can read the price of a job for seven listed preparations. [Changing just the worker given a grant](doors/README.md) breaks the calibration. It keeps only the signs of its own payments. The rhythm repeats every twelve postings, even when the price changes. What changes is the **phase of its first harmonic**. The same calibration fails on a second opening.

[Prediction before the runs](PLAN.md) · [Signed records](books.json.gz) · [Acquire](acquire.py) · [Read](read.py) · [Check arbitrary dates](cycles.py) · [Read without a launch index](RELATIVE.md) · [First arrival](ARRIVAL.md) · [LDC](https://ldc.floatingpragma.ai/?view=openwave&experiment=blind-switch)

## Ask 32 before paying for the test

Settle opening 1744, placement 1, stock four. Prepare A by clearing a single grant at 34, B at 37. A first grant at either goes straight to collection. Use a fresh copy for each comparison. Work was priced by the [job at 13 and 16](../TWO.md). After all bids have cleared, release one unit at 26. How many extra unit bids did it take for **both** listeners to receive at least three payments during this last flight?

On the blank it takes two. Either preparation alone saves one and both together save two. For duplicates the probe alone misses. One more grant at 30 suffices for either duplicate. Among all 38 possible single bidders, six succeed after AA and only 30 after BB. Thus the savings $q$ count work on this particular job. They need no frequency measurement.

On a copy of each preparation give $6n$ units to 1. When 0 has received two new payments, give 0 the same amount. No further funding during the measurement. In the five primary preparations 0 hears from 11, pays out on its first door, then hears from 5. The [older detector](../switch/RELAY.md) needed delivered marks. Here 32 simply records + for each receipt and − for each issue since launch. It ignores sender names and all clock reports.

Write D for `++--` and S for `+-+-`. Number the postings at 32 starting at one. Here is the reading for consecutive twelve-posting blocks beginning at 97 and again at $12(n-8)+1$.

| Prepared | Extra bids | At 32 | At 33 | Phase at 32 from blank |
|---|---:|---|---|---:|
| Blank | 2 | DSS | DDS | 0° |
| A or B | 1 | DDS | DDS | 60° |
| AB or BA | 0 | SDS | DDS | 120° |
| AA | 1 | DDS | DDS | 60° |
| BB | 1 | DDS | SDS | 60° |

For example, 32 sees `++-- +-+- +-+-` on the blank. It sees `+-+- ++-- +-+-` after AB. Every word has six receipts and six issues. Sampling a single position uniformly therefore gives identical odds. The **ordered** observations distinguish them. Uniform sampling is a choice of analysis. Even the 33 reference shifts on BB, so use the blank at 32 for the calibration. Two lanes at one home supply these books.

For signs $s_j=\pm1$ compute $F=\sum_{j=0}^{11}s_j z^j$ with $z=\exp(2\pi i/12)$. SSS gives zero. Replacing S by D in slot $a=0,1,2$ adds $Cw^a$ with $C=2(z-z^2)$ and $w=z^4$. Hence $F/C$ is $1,1+w,w$ at savings $0,1,2$. All have modulus one. This proves the 60° step exactly. Higher harmonics may change. The three words need not be rigid translations.

## What was held out

The [plan](PLAN.md) describes the routing pilot at $n=16$. Native settlement then used 16, 23 and 41, both receipt priorities and both traversals. The two windows coincide at 16. Check four consecutive periods in each window. Counting each matched traversal pair once gives 198 runs. For cleared preparations at 1744 the cycle argument below already fixes the longer repeating words from the shorter ones.

* All 90 primary cases at 1744 matched 32's three launch settings. Loading 0 at receipt one makes B and the pair read SSS, with period two. Loading at three makes all five read DDS. At two the shortest period is twelve for all seven preparations, including both duplicate controls. The 36 duplicate runs span all three settings.
* Move A or B or both into the release on 30 more runs at 1744. Each donor acts after reaching its own receipt 7, 19 or 43. On 16 runs at least one intake passes the requested number. The recorded dates include this overshoot. All four periods of the **later** window, after the interventions, still give the right price. Overall, **72 of 72** runs at setting two on 1744 give the correct phase at 32.
* At 519 use A at 33 and B at 34. Among 42 control runs, **zero of ten** primary cases at setting two reproduce the joint table in either window. The [whole circuit](../lattice/README.md) on 519 carries a different job. Yet [the prices of the five primary cases](doors/README.md) are the same at 13 and 16. The probe from 26 after clearance agrees with the prepared probe at every worker in all 198 runs.

## Why arbitrary payment dates work on 1744

The price after clearance follows from the [order independence of final doors](../../../../charge/coverage/all_sites/README.md). Six grants each at 0 and 1 clear in 420 issues and restore every door on the blank. We can therefore count all $n$ such blocks first and then the preparation grants, in either order. This gives exactly the prepared doors before the probe. This argument alone makes **no prediction of phase**.

For the rhythm fix setting two. Allow up to two A or B grants in total, each cleared beforehand or added at any service boundary during discharge, including together. Assume each loaded source still has enough to make its three payments at each visit through the reading. The [finite check](cycles.py) projects away the excess at such sources and information irrelevant to these signs. It keeps the next lane, 38 door positions, all other surpluses, both posting counts modulo twelve, preparation multiplicities and 0's receipt counter capped at two. Each visit uses up to three doors in order when funded. No two doors from one sender go to the same worker. Thus intake **counts** determine signs irrespective of payer priority. Before reaching two, 0 pays only from its ordinary surplus.

Start with either lane and every cleared prefix. From each reached configuration include the next ordinary service and each still allowed grant. This closes on **4,363** configurations. Following ordinary service alone, every path enters one of seven cycles. Each takes fourteen lane visits, pays 420 times and adds 12 postings at each detector. Aligning those signs to the postings counted since launch gives the table above on every cycle. BB has two cycles with the same readings. The longest paths into the cycles after the last grant take 62, 63, 56, 77, 77 and 61 visits for blank, A, B, AB, AA and BB respectively.

For example, if the last grant is in by visit $t$ from launch, $t+77+14(r+1)\le 4n$ suffices for $r$ complete aligned periods. Each source then makes at most $2n$ visits at three units each, even ignoring replenishment. This conservative bound shows how to realize any finite number of periods. Visits bound the proof. The detector uses only postings. There is no claim of endless oscillation on finite fuel.

## What this settles

The signs distinguish the three prices on these seven starts in a repeatable undriven interval after loading. Both flights depend on the same prepared doors. With a grant at 14 the same phase as the blank can accompany a different price. The blank also oscillates. Classical routing reproduces both the phase and the constant amplitude. No assumption of quantum interference is needed. OW-03 still requires the same identified excitation's independently measured rest energy to predict a stable frequency on a calibrated observer clock. OW-30 still needs a wavelength and a held momentum prediction on that mode.

Run `python3 -IBS read.py` and `python3 -IBS cycles.py` here. To repeat native settlement with the reference dependencies run `python3 -IB acquire.py`. The compact books omit elapsed dates.
