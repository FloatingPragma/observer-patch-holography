# Could either two-receipt output have one electron charge?

**There is a sharp test before the first payout.** At each output, two identical incoming tickets buy one task. If each paid contact transfers the same electric increment in integer thirds, the result differs from either unit charge by at least one third. At an independently calibrated exposure of one and a half electron turns the two predictions differ by a full half turn, the largest possible phase separation.

The tickets, dates and prices below are measured. The electric phase is a conditional prediction. A real detector could respond differently to the first and second deposits. Their local records do distinguish them.

### 2a, 2b · Resolve both deposits on one observer's clock

Continue the [Level 202 guide](MOTION.md). In the three-grant A drive, supply four grants at N and one at vacant W instead of five at N. W faces N. After N pays W, W pays N. No direct grant enters Y or Z. In the unmarked control Y = 32676982 receives twice from A and Z = 32676882 twice from N. Their respective books are `04 04 02` and `05 05 01`. The first two entries are receipts and the last is an issue to a relay. They match the earlier drive exactly. On disposable copies, each output needs **two, one, then zero** extra grants for its first payment at opening, credit one and credit two respectively.

Label a launch from 1940 with 1, Y with 2, W with 8 and both relays with 16. The T → A return brings 1 between the two A → Y payments. W → N supplies 8 between the two N → Z payments. Each output records its own date when the corresponding pair of marks first meets. Premarking A or N can bring that meeting forward. The guards on the relays let the originals reach M = 32676880. The [native page rule](../../../../../service.c#L32) preserves the first writer on a recipient once its page is filled.

| Additional marks at opening | Y date at M | Z date at M |
| --- | ---: | ---: |
| Neither | 2 | 2 |
| A has 1 | 1 | 2 |
| N has 8 | 2 | 1 |
| Both | 1 | 1 |

At its **second receipt** M already has both pages. Its compact book through its first payout is always `9b cc d8` with V priority or `cc 9d d8` with C priority across the four settings. All task prices agree. Removing a relay guard replaces the corresponding original with a page from that relay or M. Removing W's mark loses the Z date. Removing the source mark loses both. The marked B replacement also gives 2,2. Nothing here identifies where an unmarked pulse originated.

Both circulations and both physical collars reproduce the 48 trials. The five-bit labels are supplied timing controls. Each assay is on a copy and never funds a later measured payment. [Plan](DATES_PLAN.md) · [Books](dates.json.gz) · [Acquisition](dates.py) · [Independent reader](dates_read.py)

### Which electrical readings would decide the issue?

Test Y and Z separately against their own blanks at credit two before payout. Let the complete electric change in units of the magnitude of the electron charge be \((a+b)/3\). This assumes the two deposits exhaust the change and each contribution is quantized in thirds. The [rank bound](../../../../../openwave/charge/rank_two/README.md) gives a route to thirds for covered matter representations. Applying it to a payment would additionally require identifying that payment's charge with a covered transfer. Neither a matched ticket nor the gauge algebra alone supplies that premise.

If \(a=b\), \(2a\) is even and misses both \(+3\) and \(-3\) by at least one. Unit charge would require opposite parities. For example, 1 and 2 thirds add to one unit. A response depending on occupancy or receipt history could distinguish these deposits even when both compact words coincide. The two measured prices at receipt one and two show how such a distinction can be observable.

Assume a comparison with an idle arm gives \(x(a+b)/3\) turns modulo one at exposure \(x\), calibrated by an **independently identified** unit charge. Use two exposures on matched copies.

| Charge in unit magnitudes | At 3/2 exposure | At 1 exposure |
| --- | --- | --- |
| Any two equal increments in thirds | 0 | 0 or ±1/3 |
| ±1/3 | 1/2 | ±1/3 |
| ±1 | 1/2 | 0 |
| ±3 | 1/2 | 0 |

Half then zero implies an odd integer charge. An independent bound on the magnitude below three would restrict that to ±1. An oriented quarter exposure then separates the signs. At the first two exposures combined error radii for competing predictions must sum to less than 1/2 and 1/3 turn respectively to guarantee disjoint intervals. Include the exposure error at the charge being tested. A nonzero exposure uncertainty needs a bound on the possible charge or an equivalent direct phase-error bound. [Lean proof of the gaps and residue tests](DepositParity.lean)

### Why the three-valued meter needs its own calibration

The measured changes at credit two are +1 at Y and −1 at Z **modulo three**. Suppose this meter were determined solely by electric charge, additive on a domain including a third-unit standard, its repeated sums and their opposites. Any three identical copies give zero modulo three. Every integer electric charge would then give zero, including the electron. The observed nonzero residues rule out that joint interpretation for a unit-charged output. An integer-only domain, a meter also sensitive to another property, or missing composition of independently measurable thirds avoids the implication.

The [protected reading theorem](../../../charge/neighbourhood/panels/README.md) concerns the total response of settled stocks and doors under exterior grants. It gives no individual electric phase at these two unsettled outputs. The dates, work prices and signs leave the electric action, spin, mass and photon identity open.

Run `python3 -IBS dates_read.py` and, with the native dependencies, `python3 -IB dates.py`. From `Lean/` check `lake env lean ../model/candidate_laws/level_indexed_repair/experiments/particle_identification/photon/charged_target/converted_pair/DepositParity.lean`.
