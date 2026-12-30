# A spent source changes individual flights but preserves their stationary distribution

Observer 0 spends one grant and lets the extra unit drain. At phase zero of the first opening the next free probe from 0 changes from **0 → 7 → collector** to **0 → 65 → 0 → 33 → collector**. Both ends sign each working transfer. Nevertheless, if every phase of the measured six-step source cycle is used once, the distribution of entire fresh routes is exactly the same before and after the spent grant.

This is an ordinary level-indexed repair experiment on a **supplied four-observer aperture** cut from the Level 2 screen. Observer 0 and neighbours 7, 33 and 65 are the working stations. Each starts with one unit. The outer doors pay an absorbing collector. The payer records its exit door and the collector’s stock increases. The collector has no receiving notebook. The source cycle starts at the prepared phase without a transient, for both hand seeds and incoming priority orders. [Prospective protocol](PLAN.md)

| Hand seed | Changed complete routes after one spent grant, by launcher (0, 7, 33, 65) | Changed launcher’s own fresh book, same order | Uniform-phase total variation | First-three-phase total variation |
|---|---|---|---|---|
| 1477 | 6, 4, 5, 5 of six phases | 6, 4, 4, 4 of six | 0 for each full route | 1/3 for each full route |
| 2026 | 6, 3, 4, 4 of six phases | 6, 3, 4, 3 of six | 0 for each full route | 1/3 for each full route |

**The cycle.** A single grant at 0 enables one extra unit to travel until it drains. All four working stocks then return to one. Only the cyclic hands can change the next ordinary unmarked route on this cleared apparatus. In six such releases, 0 makes nine issues and each neighbour makes three. Their hand positions return. Their receipt and issue journals keep the added entries. Each probe runs on a fresh copy. Two source grants admitted together shift the resulting route table by two phases. Six grants admitted together, and a single spent grant followed by five separate grants, restore every probe route individually.

**Which outcomes are invariant?** Write $Sx_i=x_{i+1}$ for cleared phase $i$ advancing by one source grant, with indices modulo the cycle length. For a fixed probe let $K(y\mid i)$ be its fresh observable outcome law at that phase. A dose acting as $S^q$ changes the conditional law to $K(y\mid i+q)$. Uniform sampling simply permutes these terms. The complete ordered route, all fresh clock increments, visits, transfer counts and the terminal payer/exit therefore have exactly the same joint distribution. A fixed stochastic probe or a fixed future programme on copies also qualifies if its conditional behaviour depends only on this recurring configuration. Original notebook histories remain available to the observers.

For general phase weights $p$, write $(S^q p)_i=p_{i-q}$. The triangle inequality gives
$$
d_{\rm TV}(Kp,K S^q p)\leq \tfrac12\sum_i|p_i-p_{i-q}|.
$$
Shift-invariant phase weights suffice for zero contrast. Other distributions can also give zero for a detector that combines phases. Weighting just the first three phases equally realizes the upper bound **1/3** for every launcher after one spent grant. With uniform phases, 0’s *absolute* number of earlier issues just before the probe has total variation **1/6** between arms. It retains evidence of the added pulse. These weights describe exact comparisons between the measured specimens.

**An observer can read the missing correlation.** Before choosing whether to spend one new source grant or none, observer 0 reads its own prior issue count modulo nine. For phases 0 through 5 the readings are 0,1,3,4,5,8 at seed 1477 and 0,1,2,3,7,8 at seed 2026. They distinguish all six phases and repeat after a whole cycle. Suppose the source bit is fair and independent of the uniform starting phase. The next probe’s fresh route carries **zero bits** about that choice by itself. Given 0’s *pre-intervention* phase record, it carries one bit on every phase where the two possible routes differ, zero on the others. Thus the mean information in bits is each entry of the first count column divided by six. Conditioning only the launcher’s fresh book on 0’s prior phase gives the second column divided by six. For launcher 0 this is one full bit in that single observer’s two records together. This entropy comparison concerns the specified prepared source choice and records. It supplies no regional gravitational entropy.

**Stored-work control.** Remove the resident unit at 0 from the original mounting. One grant at 0 now buys no payment. It fills the vacancy, after which the four free probes reproduce the original routes. The bid for the first issue at 0 is one grant when occupied and two when vacant.

This excludes a persistent bias in fresh routes from these spent pulses on the measured stationary phase ensemble. A retained source that changes the stores, a different phase law, or a probe that consults the source’s lasting journal can give a different comparison. The release here tracks a unit of payable work; material free fall, proper durations and spatial ranges still require independent measurements.

Run `python3 -ISB read.py` to reconstruct the routes, source bids and information comparisons from [the records](books.json.gz). Run `python3 -IB acquire.py` in the usual simulator environment for a byte-for-byte native replay.

[Equal total funding in each exposure gives a signed two-observer entropy contrast.](order_entropy/README.md)
