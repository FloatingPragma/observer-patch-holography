# A fourth observer can distinguish two timings of the same returns

Observer 72 receives three payments from 51 at its credits **1744, 1747 and 1750**. In one release the network’s paid records force **zero, then three** intervening ticks on Ada’s clock. In a second release the laboratory allows all three ticks to occur before releasing the excitation. Ada, 51 and 72 have identical complete local notebooks across these two preparations. At credit **1935**, observer **34** receives from **53** in the first preparation and from **57** in the second. [Native books](books.json.gz) · [Orderings, funders and work](readings.json)

### The same flight and the same work

Start at the archived bounded Level 202 cut with one moving unit at 49. Supply one reference unit at 72 and one extra unit at 51. Immediate release admits 51’s unit upon reaching a specified entry in its own journal. The clearance control releases it after the background has finished. The same 142 additional tickets are issued at the same payer entries and credits throughout the 36 enrolled flights that actually release the unit. The three door-2 payments from 51 to 72 are ordinals 582, 583 and 584. Each spends the one available unit at 51 and leaves zero. This tests **1**, persistence and paid work, and **2a**, observer timing. The work follows from native bilateral payments, the local grant ledger and the [single-excess departure theorem](../Departure.lean). Its physical energy scale remains open.

### Which clock facts can the observers establish?

In the original preparation the reference grant enters 72 at entry 3483. Compare the immediate release at 51’s entry 3483 to the clearance control. Both admit 51’s grant at its credit 1740. Ada, 51 and 72 have identical 3,931-, 3,497- and 3,505-entry expanded journals respectively. All pages, labels and clock marks on the 3, 9 and 10 payments they receive after the common cut also match. In both runs, the three payments bring 72 reports of Ada’s credits **1953, 1953 and 1956**.

Pooling more stations’ books gives a different conclusion for the two preparations (**2b**, matching tickets and causal order). In the immediate arm every possible ordering puts all three of Ada’s ticks after the middle return and before the last. Only the original unit at 49 can finance them. In the clearance arm the books alone allow **all ten pairs** of nonnegative tick counts that sum to at most three. The laboratory’s clearance protocol establishes that all three ticks occurred before the release. Each can only be paid by the reference unit from 72. Ada’s complete book and all her incoming packets also match their respective dark controls. Seventeen other stations’ paid books differ between the two arms. The first reading at 34 used here is ticket (53,1,642) or (57,1,645), in both cases its entry 3872 at credit 1935. [Independent order and funding check](check.py) · [Earlier causal paths](../bracketed_ticks/README.md)

**How accurately could both clocks be uniform?** Assume a continuously running exterior clock with rigid tick spacing τ throughout both intervals, including their ends. Write the two durations as d₁ and d₂. Zero intervening ticks requires d₁ ≤ τ. Three strictly interior ticks require d₂ > 2τ, hence **d₂ > 2d₁**. Normalize a common steady-rate fit to 72’s credits and write the three receipt times as (0,3,6) plus residuals (e₁,e₂,e₃), with a free origin. Then e₃ − 3e₂ + 2e₁ > 3 requires max |eᵢ| > **half a receiving credit**. The infimum can be approached with alternating residuals (+ε,−ε,+ε), ε just above ½, and a suitable exterior clock phase. Ada’s three observed receipts establish the counts. Uniform coverage, proper tick duration and a recurring material phase are separate physical premises.

### Does 34’s single receipt predict the timing on a new release?

Calibrate on seven local releases at 51 and one clearance control with the reference date fixed. Freeze the forecast before admitting 72’s grant at its first or second later receipt. All four held comparisons pass. Then cover the full grid below. A 53 receipt predicted that the global records force (0,3). A 57 receipt predicted that (0,0) is allowed. These are different strengths of prediction. [Frozen test](HELD.md) · [Four held readings](held-readings.json) · [Full 40-setting grid](grid.json)

| Settings on the bounded preparation | Reached the release | 34’s payer | Ada counts allowed by the paid order |
| --- | ---: | ---: | --- |
| Entries 3483–3487 at 72 crossed with entries 3477–3483 at 51 | 31 of 35 | 53 | Only (0,3) |
| Same five reference entries, release 51 after clearance | 5 of 5 | 57 | All ten pairs |

With reference entry 3485 or 3486, 51’s entries 3480 and 3482 fall inside a committed half-service. Its exact-entry callback never fires in those four trials. Changing the gate can also change which grant financed Ada’s ticks while leaving her acquired records equal. For example, with reference date 3483 and 51 released at 3482, either 49 or 51 can pay each tick. Waiting until 3483 leaves only 49. This links the particle team’s observation about recovering prior funding from local dates to a distinct question about financing a specific later ticket. [Local funding comparison](../../../particle_identification/charge/TURN.md#what-an-observer-can-recover-from-the-dates)

### Can 72 read 34’s answer on the returning excitation?

Yes. Mute the fifth label from the opening, and give 34 a local switch that sets it upon receiving from 53 at its enrolled entry. On the three 51-to-72 returns, 72 receives fifth bits **0,0,1** for the immediate arm and **0,0,0** for the cleared arm. A complementary payer-57 switch gives 0,0,0 and 0,0,1. A silent switch gives zeros in both. The third ticket carries the bit at 72’s entry 3503, credit 1750. When the bit is present, 72 has already received it from 103 at entry 3499. Each of the six acquisitions preserves all 7,793 post-cut paid words after projecting out the reporter bit. The paid path transmits 34’s observation. The complete timing statement comes from the pooled original books. [Protocol](REPORTER.md) · [Actual sent and received masks](reporter.json)

The 36 predictions characterize this finite preparation family. A clock or phase calibration transferable to an independently prepared excitation still needs its own measurement. OW-02, OW-03 and OW-30 remain open.

### Reproduce

Run the following commands in this directory with the candidate environment. The independent reader uses the Python standard library. Its optional `--cross-check` inserts each proposed order in the full graph and checks for cycles.

```sh
python3 -IB acquire.py
python3 -IB acquire.py --held
for j in 3484 3485 3486 3487; do python3 -IB acquire.py --extra-date "$j"; done
python3 -IBS check.py --cross-check
python3 -IBS check.py --held --cross-check
python3 -IBS check.py --grid
python3 -IB reporter.py
```
