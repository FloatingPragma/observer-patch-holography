# Which return is early when one grant pays for the same dated job?

One release at 1357 visits clock 1712 four times. Its **third visit arrives earlier on launch door 0; its fourth arrives later**. The observed work at the third visit is identical: one arrival replaces exactly one local grant on the same paid task. These are visits of a single freely routed unit. No pulse train is sent from 1357. [Single-source routes](../README.md) · [56 new native exposures](books.json.gz)

| Local comparison | Door 0 | Door 1 |
| --- | --- | --- |
| First mark at 1765 against its 6-contact reference, previously measured | Tie | Tie |
| Third mark, recorded by 1719 at its 24-contact pilot receipt | 3 | 0 |
| Third mark, recorded by 1719 at its 40-contact pilot receipt | 3 | 0 |
| Pilot that ties receipt of the third mark at 1719 | 18 contacts | 48 contacts |
| Fourth mark at 1765 against its 58-contact reference, previously measured | After reference | Before reference |
| Price at 1719 for the specified issue to 1714, before → after the third-mark receipt | 1 → 0 grants | 1 → 0 grants |

**What 1719 reads (2a, 2b).** At its third credit, 1712 sends the only freely moving unit to 1719. The receipt delivers the source clock’s actual mark 3. An independently funded pilot approaches 1719 through 1716. The pilot is on a disjoint path until its last contact, through all tested deadlines on both openings. At the 24-contact pilot, 1719's own book contains the third mark on door 0 and only the incoming pilot on door 1. The same prediction holds at the withheld 40-contact pilot. Varying the pilot around the third arrival finds a tie at 18 or 48; reversing only the receiving priority reverses the order at the respective tie. The tested lengths label the reference routes. Using their order does not assign a physical duration to an individual contact. [Plan](PLAN.md) · [Bilateral reconstruction and source widths](read.py)

The full work comparison is made with the pilot absent and again on **the actual 52-contact pilot shots**, where the mark has arrived before the reference in both arms. On disposable copies offer 1719 its next issue before any further input. Before the mark it must receive one local grant. Immediately after the mark, with no added grant, 1719 pays 1714. The payer’s second issue and the payee’s second credit, both door words and both endpoint names coincide across the two bids and both preparations. The untreated shot then makes this very payment by ordinary service. This establishes the marginal value of the receipt on the named task.

**Why a second inlet matters.** On door 0 the 16-contact pilot arrives before the third mark and can buy exactly the same free 1719→1714 payment, including both ordinals. Its receipt carries report 0. In the source-off control a pilot arriving alone can also fund a payment, now through 1719’s first ready door. As a positive timing test 1719’s report on the 24- or 40-contact pilot distinguishes both enrolled launch settings on their individual trials. The equal third-mark work bids alone cannot distinguish them. Each race ends on the first pilot contact with the science route. The reader verifies every earlier science ticket against the untreated flight. An earlier pilot could change the later route, so the fourth measurement uses the preserved, separately timed [fourth-mark preparations](../held.json.gz).

### A held test of two uniform frequencies

Suppose successive visits at 1712 marked equal-phase cycles of one oscillator, with a constant period on each launch. Even allow the two periods to differ. Write d₁, d₃ and d₄ for the door-0 time minus the door-1 time at each visit, in one calibrated time unit. The first mark is the time origin for each oscillator’s phase. If the periods are p and q then

$$ d_3=d_1+2(p-q),\qquad d_4=d_1+3(p-q),\qquad d_1=3d_3-2d_4. $$

With truly aligned first marks, the late fourth on door 0 predicts a **late** third. The new detector finds the opposite order. This test needs a repeatable relation between science launch and reference launch, bounded timing differences inside a tied intake, and stable transfer delays from each sampled visit to its receiver across the two settings. The different receivers may choose independent clock zeros. Their durations must share a scale for the numerical bound.

For a quantitative version, let |d₁| ≤ δ, let the door-0 third mark lead by at least A, and let the door-0 fourth mark lag by at least B. If each measured difference is within ε of two uniform-period trajectories, then **3A + 2B − δ ≤ 6ε**. This identifies the timing precision at which the uniform-cycle reading would fail. If elapsed times were proportional to contact counts on these guides and the transfers were matched, the differences would be 0, −30 and +4 contact units. Every such uniform-period fit would then miss at least one difference by 49/3 units. The measured native result is the reversal and its independent reference receipts. No two clock rates or durations in seconds were fitted. [Checked timing inequality](UniformMarks.lean)

For **OW-03, OW-30 and OW-31** the oscillator to be calibrated is the physical phase of the excitation. Here one rooted release has repeatable, independently timed internal visits and a paid work reading at its third mark. Following a route and revisiting an observer at irregular intervals explains the entire record. Identification of those visits with equal phases, independent phase-sensitive measurements, carrier identity and a conversion of the work standard to projectile energy remain open. The results also give a control for attempts to label the [four-against-five energy comparison](../../loss/work/frequency/colour_batches/README.md) by the timing of an individual hit.

Run `python3 -IBS read.py` to compare all bilateral tickets, prices, reported marks and held timing orders. Run `python -IB acquire.py` with the reference law's dependencies to reproduce the records on the two bounded Level 202 physical collars (12 and 13).
