# Three paid reports read the order kept by the catcher

At observer **33363974**, the three courier receipts on its second pass still determine which of six orders it recorded. Before this experiment, every exterior notebook agreed across those six preparations. We let the catcher consult its own old receipts when answering three paid questions. The neighbours then identified **all six orders** by comparing signed entries on their own clocks. Every order used nine fresh grants, the same twelve directed payments and the same 393 subsequent free payments. [Earlier shuttered preparation](../README.md) · [Report books](books.json.gz)

## Which receipts bought the answers?

Start at the end of the original second triple on the continuously occupied catcher. Its seventh credit has arrived, it holds four grants, its three pair pages are full, and its three pending replies are already funded. Each new trial reproduces the earlier opening, its local funding, every page and every observer word up to this point.

Label the three neighbouring buyers 0, 1 and 2 in door order: 33363971, 33363973 and 33363969. Give each buyer three grants at its present local entry, before the reporter reads the order. Each buys one whole three-door turn. On its third purchase it pays the catcher. Buyer 0 asks whether 1 arrived before 2, buyer 1 whether 2 arrived before 0, and buyer 2 whether 0 arrived before 1.

The reporter consults only the three signed incoming doors at local entries 8–10 of the catcher's notebook. For “yes” it releases the catcher's pending reply before that buyer's payment. For “no” it releases the same reply after receiving that payment. Each buyer thus receives once from the catcher and pays it once. **Receive then pay** means 1. **Pay then receive** means 0. The admission dates, grants, doors, marks and payment counts are identical across orders. The local order of issue and receipt carries the answer.

| Prepared order | 012 | 021 | 102 | 120 | 201 | 210 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Three buyers’ answers | 101 | 001 | 100 | 110 | 011 | 010 |

The opening and service opportunities are supplied apparatus. The catcher uses a local reporting programme to release an already funded response. Its ordinary unaided service still issues by stock and door and never reads these old words. With the reporting switch held at 101 on all preparations, even the three buyers together receive the same answers in every case. Inverting the report instead complements each of its three bits while the recorded input stays fixed. Both controls use the same tickets, funding and local comparison protocol. The two Level 202 collars and both local receipt priorities agree on all 36 preparations and controls per collar. [Native acquisition](acquire.py)

**An indistinguishable alternative on actual runs.** Compare direct reporting on 012 with inverted reporting on 210. Every exterior word, retained page and funding entry agrees, including the responses and free continuation. This holds for all six choices of order and their reversals. At the end of the funded questions the reader of the native service can check that all registers used by the next repair agree, including stocks, doors, pages and clock frontiers. Only the recorded words carry the distinction. Switch off the mounted reporter. Every subsequent ordinary purchase chosen from those identical exterior notebooks returns the same next reading on the two preparations, by induction. An external buyer can therefore never decide which member of this pair was prepared using those purchases. Asking the catcher to consult its old record again is an additional measurement. [Archive reader](read.py) · [Native issue and receipt rules](../../../../../../../../../service.c)

## Two observers can learn what none can learn alone

Enroll either 012 and 210 with equal weight or 021 and 120 with equal weight. These are two explicit mixtures of definite orders. The complete individual notebook of **each of the 49 exterior observers** has exactly the same distribution under both menus, including the local words through clearance, funding and retained pages. At buyers 0 and 1 each single reading is equally likely to be 0 or 1. Compare their actual same-trial reports: they always **disagree** in the first menu and always **agree** in the second. This classification has four correct outcomes in four possible enrolled preparations at each priority. It needs the association of the two receipts with the same preparation. Buying a sign reversal on the local reporter changes neither classification.

## Exactly what an adaptive measurement can recover here

Let $p_h$ and $q_h$ be two populations on these six complete prepared histories. Any fixed later purchase programme on this apparatus, including one that adaptively reads the catcher's own notebook, has a conditional response distribution $K(y\mid h)$ on each history. Select the measurement independently of the population label and include every outcome. The difference in probability of any reported event is at most $\tfrac12\sum_h|p_h-q_h|$. The three reports identify $h$ on every trial, so the observers attain the bound by counting the orders for which $p_h>q_h$. This gives the exact best distinction for **every** pair of classical populations on these preparations. With the shutter closed and no history-dependent reporter, the earlier exterior equivalence gives zero distinguishability instead.

The joint signal here is fully predicted from ordinary order populations. On these six fixed preparations two labels assigning the same probabilities to the same complete histories remain indistinguishable after every such adaptive readout. This identifies which data a proposed electric phase detector must add: a change in a paid reading at fixed order populations under a common drive, with independent source and detector controls and no order-dependent reporting instruction revealing the drive. A coherent source or an electric minus sign on this product remains unmeasured. [Phase-sensitive two-copy test](../../../../../../../../../openwave/charge/returned_commands/interference/two_copies/repeated_channel/README.md)

Run `python3 -IBS read.py` to match the bilateral payments and reconstruct both populations. Run `python3 -IB acquire.py` with the native simulator environment to reproduce both collars.

[What the surviving order excludes for any later phase test](order_survival/README.md)
