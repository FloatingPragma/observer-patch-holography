# What does a receiver hear when three units at V have two different origins?

**Observer 32674332 distinguishes two preparations at its second credit after just one incoming payment at V is changed.** It hears 32674323 in one and 32674335 in the other. The same answer also occurs on preparations with different predicted signed amounts. With an independently marked inlet, a second observer reads the origin of the work on its first credit. [Paid books](books.json.gz) · [Independent reader](read.py)

## Three ways to fund the same three issues (2a, 2b)

Use the earlier [29-resident Level 202 guide](../../README.md) with V = 32674326. Its two returning neighbours A = 32674323 and B = 32674325 initially point at V. Its third neighbour is C = 32674321. All begin on the same ready doors, with their own residents. Mount the purchases below, then give V three issue opportunities. Each time it pays A on issue 1, B on issue 2 and C on issue 3. Each payee records its credit 1. Resume ordinary service to clearance. The direction tables agree under both incoming priorities and both collar widths.

| Intake at V | V’s predicted signed increment | Actual later receipts at V after it pays the three neighbours | Payments from the three issues through clearance |
|---|---:|---|---:|
| Three direct grants | +3 | Both A and B return one payment | 21 |
| One direct grant plus A→V and B→V | 0 | Neither returns a payment | 17 |
| Same mixed intake, restoring each inlet’s ready door | 0 | Both A and B return one payment | 21 |

The last preparation buys two more issues at each inlet just after its sale to V. Both side payouts go into custody where they arrive. V receives nothing from these side sales. All working stocks and ready doors now match the direct arm at release. With blank messages, every station’s fresh sequence of issues, receipts, directions and message bits through clearance agrees with the direct arm. Earlier local clocks and the observers’ existing books can still identify the preparations. In the unrestored comparison only V, A and B have different fresh words.

The increments in the second column are **held predictions** under the [two previously qualified accounting conventions](../README.md), in their calibrated source unit. They extend the conventions from single flying admissions to a combined intake. V’s admission price is +1. In the receiver-only convention each receipt at V contributes −½. In the direction-sensitive convention the two returning contacts contribute +1 and −2 in unknown order. Both conventions therefore predict +3 versus 0. The observed purchasing power is three in each arm. The readings do not measure those signed numbers electrically.

## Change only V’s second receipt

Give V one grant. In the AA and AB arms, A pays V once, then makes two more funded issues that put its side payouts into custody. A again points at V and B still points there. Identical local books and grants precede the final sale. Fund either A or B to make that sale. V receives it on credit 2. In BA and BB, use exactly the same procedure with B as the first payer. The preparation changes the second payer by one real receipt while preserving V’s stock, ready direction and issue budget.

| V’s first and second incoming payer | Predicted increment under a directional integer convention | Receiver-only half convention | Next payer heard by 32674332 |
|---|---:|---:|---|
| AA | +3 or −3 | 0 | 32674323 on credit 2 |
| AB | 0 | 0 | 32674335 on credit 2 |
| BA | 0 | 0 | 32674323 on credit 1 |
| BB | Opposite of AA | 0 | 32674335 on credit 1 |

Every possible directional assignment must move the prediction by three units when just the second payer changes. Its sign awaits an independent signed calibration. The detector’s later payer follows the **last inlet**. Even the complete fresh physical direction words of AA and BA coincide, as do those of AB and BB. The earlier working-clock ordinals can distinguish the earlier payments. The positive AA/AB comparison alone would misidentify a route reading as sensitivity to the integer amount.

## A control at the common receiver

Keep the opening, guide, grants and detector fixed and independently mark A with one source label. Repeat the direct, mixed and restored-mixed preparations. On C’s **credit 1**, always from V’s **issue 3**, its received message bit is 0 for the direct grants and 1 for both mixed preparations. C’s next issue carries the same bit. In all three unmarked controls C instead reads 0. These are actual native messages. An independently attached reporter can therefore carry provenance over the common final contact even where the paid directions agree. Its two readings supply neither the signed handoff magnitude nor an electron unit.

**Can C recover the unsigned prediction?** Give A label 1 and B label 2 on the same opening. On its first credit, still from V’s third issue, C reads **1, 3, 3, 2** for AA, AB, BA, BB. It sends the same word on its next issue to 32674416. On this enrolled menu of exactly two inlet receipts and one direct grant, 1 and 2 identify a repeated inlet, while 3 identifies both distinct inlets in either order. C can therefore forecast a magnitude of **3, 0, 0, 3** under *every* admitted directional integer convention. The independent receiver-only half convention predicts zero throughout. The message copies the enrolled inlet labels. An independently calibrated signed probe is still needed to distinguish the conventions or fix the orientation. The inference uses the known number of receipts; a repeated message bit alone does not count the number of its arrivals.

Run `python3 -IBS read.py` to match both ends of every payment and check the contrasts. With NumPy and the native compiler, `python3 -IB acquire.py` repeats all fourteen preparations under each incoming priority and on both collar widths and compares the resulting archive.


## Two calibrations on the same marked receiver

Keep both inlet labels in place and repeat the three-direct-grant and restored mixed preparations. In two additional acquisitions, C’s **first** receipt from V’s **third** issue carries word 0 on direct funding and word 3 on one payment from each inlet. Earlier, in this identical mounting, receipts AA and BB gave words 1 and 2. The two working collars and both receiving priorities agree. [Additional books](anchors.json.gz) · [Reader](anchors.py)

Calibrate a binary indication of magnitude three versus zero in source units. Both proposed current accounts predict three for direct and zero for mixed. Require the magnitude indication to be invariant under interchanging the two named inlets. There are exactly two ways to assign indications to C’s four measured words:

| Indicate magnitude three when C receives | Direct | Mixed | Two A | Two B |
|---|---:|---:|---:|---:|
| Neither inlet is marked in the receipt | 3 | 0 | 0 | 0 |
| The receipt does not carry both marks | 3 | 0 | 3 | 3 |

The first reading realizes the recipient-only account and the second realizes the directional integer account on this finite menu. Both can be reconstructed from C’s identical raw notebook. Consequently one independent magnitude measurement on **either** repeated inlet suffices to choose between these two calibrated predictions if its response is qualified and the assumed current transfers to this preparation. A second origin label or more readings of the same two calibration preparations cannot make that choice. The independently input labels identify the sources of the work; calling either binary indication electric requires a separate coupling measurement.

Run `python3 -IBS anchors.py` and, for native replay, `python3 -IB acquire.py --anchors`.

### What happens after a real replacement?

At C’s second credit a [physical exchange](product_exchange/README.md) preserves every native record while changing which payment the laboratory releases. A [five-observer instrument](working_phase/README.md) distinguishes equal-work inputs at different positions and the same catch under opposite reference settings. A replacement at C restores the entire signed response. The [port-actuator control](actuator_control/README.md) independently detects an explicit command and tests whether that command participated in the matched intake.
