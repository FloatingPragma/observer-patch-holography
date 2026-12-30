# How far can a small group follow a signed charge reading?

**Four working contacts on the surplus alone, five within radius one, and eight within radius two.** These are exact maximum displacements for a fixed [grounded meter in ninths](../../README.md) with initial reading +3 or −3. A group of radius two that must keep **every** allowed calibration right can go seven contacts. If each individual door change outside the group must have zero weight, the limit is six.

These are bounds on a reading on the **complete Level 5 chart, placement one**. They cover all starting doors, including those left by earlier clearances, with one resident at each worker and one new grant. After the grant allow only ordinary service through the tested arrival. The positive examples below start from the actual stock-four, seed-87491 clearance. No individual hand is set or door serviced by command.

[Observer comparison](PLAN.md) · [Geodesic trials](books.json.gz) · [Longer paths](folds.json.gz) · [Proof and search](PROOF.md)

## 2a · The comparison travels with the arrival

Count a distance in shortest working contacts between registers. At each working receipt centre a ball of radius $r$ on the recipient. The members compare their current doors to their own doors just before this grant. An issue $u\to v$ adds $w_u-w_v$ modulo nine to the payer's door term. Add the door terms of all members to the weight of the one surplus. This is the [moving regional sum](../../../moving_region/README.md) at the finer calibration. We require the same initial reading at **every** arrival through the claimed displacement. Each arrival is dated by its recipient's own credit. The pooled records need no exchange rate between clocks. Pooling is an analysis of those records. It does not supply an additional message to the recipient.

### Two opposite readings on paired flights

After clearance admit six grants at 466 and ten at 467 together. Let the 8,503 payments clear. Now try a single grant at 466, a single grant at 467, or both together, on separate copies of this preparation.

| Launch | Successive recipients | Credits in the same order | Stock readings at launch and the first four arrivals |
|---|---|---|---|
| 466 | 301, 312, 291, 294, 293 | 2254, 2247, 2314, 2308, 2240 | 3, 3, 3, 3, 3 |
| 467 | 300, 313, 290, 295, 292 | 2262, 2253, 2319, 2310, 2243 | 6, 6, 6, 6, 6 |

The same five paid edges and both issue and receipt dates occur on the joint run. They traverse the same sequence of homes on opposite register lanes. In the reference calibration the fifth arrivals instead have stock weights 2 and 7. The adjacent payer's changed door supplies the missing +1 or −1. All nine calibrations keep the full reading within radius one for that step. The joint test checks tickets. It does not establish that every two-surplus history can be decomposed uniquely.

Without the preparatory grants, a grant at 466 returns to 301 on the third payment. A grant at 467 leaves the constant-weight region on the first. A different test lets one grant at 5673 clear and follows the next one. It reaches 5727 on credit 1818 at distance six. The radius-one reading fails and radius two retains every nonzero door contribution through that arrival.

## 1, 2b · The effect of doubling back

For the two launches in each row, use separate copies after the **same** preparatory batch has cleared. The batches and paid contacts are in [the archive](folds.json.gz). The launches visit paired lanes of the same homes. Each starts at 6 or 3 respectively.

| Launches | Preparatory grants | Payments to the two tested arrivals, per launch | Receiver and credit | Displacement | Meters retaining the reading within two contacts |
|---|---:|---:|---|---:|---|
| 800, 801 | 20 | 14 | 1000 at 2411, 1001 at 2412 | 8 | Three each, including the reference |
| 23753, 23752 | 17 | 12 | 23723 at 1771, 23722 at 1769 | 8 | Three each, covering the other six |
| 40352, 40353 | 15 | 11 | 40419 at 1460, 40418 at 1463 | 7 | All nine |

On the fifth payment after launch at 800, the reference door terms outside radius two are 2 at 800 and 7 at 576. They sum to zero. The correct total travels farther than the support of all its changes fits inside the ball. The seven-contact runs likewise use cancellations.

The launches and preparatory grants were chosen by search, then measured with native service. The bounds concern any one new surplus on this chart. Larger collections, a different reader and the complete Level 202 chart require separate arguments. The signed source readings have no established coupling to electric or weak fields. These short flights give no evidence of different inertias or species.

Run `python3 -IBS read.py` for the independent ticket reconstruction and finite search. With the native dependencies run `python3 -IB acquire.py` and `python3 -IB folds.py` to regenerate and check the two archives.
