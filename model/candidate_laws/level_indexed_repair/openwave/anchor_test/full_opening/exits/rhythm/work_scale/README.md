# Can the price of a job identify the recurring excitation?

**2a and 2b · OW-02, OW-03 and OW-30.** On [opening 1744](../../TWO.md) observers 13 and 16 receive **identical signed probe records** after two preparations. Yet observers 11 and 18 count twice as many pulses on one as on the other. Even changing the probe site and the test for a successful job cannot give a universal conversion of this type.

[Replay](read.py) · [Native records](../frequency/records.json.gz) · [Additional record](extra.json.gz) · [Acquire](acquire.py)

## A direct comparison

Use the [same preparation and detectors](../frequency/README.md) throughout. Clear the listed unit grants separately. Release 240 at 1 and 240 at 0 on its second new receipt. Count pulses on postings 301–420 at 11 and outgoing counts 120–167 at 18. In each row the two observers mark the same direct payments. A rate of one means four pulses spaced by 30 postings at 11 and 12 issues at 18. A rate of two halves both gaps. Zero means no marks in these windows.

After clearance, price the job by the fewest extra grants needed before one probe grant at 26 gives 13 and 16 at least three receipts each. A bid can go to any of the 38 workers. Clear each bid separately. Count only the probe's receipts.

| Preparation | Rate | Extra grants needed | Saving from blank |
|---|---:|---:|---:|
| Blank | 0 | 2 | 0 |
| 34 | 1 | 1 | 1 |
| 37 | 1 | 1 | 1 |
| 34 then 37 | 2 | 0 | 2 |
| 23 then 37 | 1 | 0 | 2 |

The last preparation reproduces **all 120 signed postings at 11** on the 37 trial in this window. It reproduces the **entire probe books** of the double-rate trial at 34 of 38 workers, including 13 and 16. Only workers 20, 23, 29 and 34 can tell those two probe outcomes apart. This holds under both receipt priorities. Thus the work reading and the pulse can vary separately.

## A finite exclusion for any fixed probe

Keep the calibration of two bids on blank and one saved bid per rate unit. Can a different fixed probe site and a different success test on its receipts rescue it? The required prices are 2, 1 and 0 at rates 0, 1 and 2.

* **Receipt totals.** Try each of the 38 sites as the probe. With no bids, compare the vector of all 38 receipt totals after the double-rate start (34,37) to the same vector after three rate-one starts. The start (14,37) matches for 32 sites. Adding (23,37) covers two more and (34) covers three more. Any test accepting the double without a bid must accept a single without a bid at those 37 sites.
* **The remaining site, 13.** A rate-one start (8,23) must be able to buy success with one bid. For **every** such bid the quiet start (8,34) can buy the identical signed probe books with one bid too. Copy the bid site except that 12 becomes 15 and 23 becomes 12. This contradicts a price of two on the quiet trial.

We also allowed **any test on the complete signed books of the probe alone** at each site. Use the [finite release replay](../frequency/domain/README.md) on all 38 singles and 741 nondecreasing pairs, including repeats. Retain only jointly regular readings on matching payments. There are 241 quiet, 360 single-rate and one double-rate starts. For every fixed probe the checker finds at least three single-rate starts for which **every** one-bid probe path is also obtainable on a quiet start with at most one bid. Each path specifies every issue and receipt in order. The quiet start may differ between bids. No such job can give the required prices.

This is a retrospective test. The first comparison replays native records. The receipt proof adds [one native preparation](extra.json.gz) at both priorities, checked in both traversal directions. Alternative probes, bids and the larger set of starts are finite calculations under the same repair. Run `python3 -IBS read.py` here and, with the simulator dependencies installed, `python3 -IB acquire.py` to reproduce the additional record.

## Further test

[Every possible first bid](first_bid/README.md) extends the exclusion to jobs with arbitrarily many probes chosen from the fresh results. Starting 11 and 18 together shows why the first funded site matters.

## Scope

The price on the original preparations survives a complete release. That establishes a repeatable capacity to perform a particular job. It does not identify conserved energy of the pulse. The exclusion concerns one fixed probe, its own postings, the stated unit prices and identifying all signals by rate alone. It leaves open richer work protocols, mixtures of jobs and physically distinct signals of the same rate. A useful next test would let a load absorb a pulse and check independently for both a gain in work at the load and a corresponding loss at the source.
