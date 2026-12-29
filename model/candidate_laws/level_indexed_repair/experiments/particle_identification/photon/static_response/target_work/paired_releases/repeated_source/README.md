# Five rounds of paid work identify both release sites

Six observers can identify **which two of six homes repeatedly receive a grant**, including the case where both go to one home. Each catcher reports the number of extra grants it needed to pay three jobs. Five rounds distinguish all 21 unordered pairs, whatever doors the ring had on commissioning. Four rounds can leave an adjacent pair indistinguishable from two grants at one home. [Observer notebooks](books.json.gz) · [Blinded reader and controls](read.py)

## 2a · What the observers measure

Use the six occupied ring homes and their six neighbouring catchers from the [single-release experiment](../README.md). Give each catcher one resident. Hold the twelve exterior receivers throughout. Commission the ring with one grant at each ring home and let the ring homes pay freely in round-robin order until all six refuse. Keep the catchers parked through clearance. Each catcher now tries to pay three jobs. At each refusal it receives one grant and retries. The three successes pay each neighbour once. Its balance and door return to their original values. Each exterior payee keeps its grant. Each ring home receives one grant towards the next trial. Repeat on the **same equipment and books**. This costs real funding, and the apparatus supplies the order of offers, the parked outlets and the repeatable source.

In each science round add two grants simultaneously at the unknown pair. Repeat the clearance and read the six prices. A catcher's clock is its ordered sequence of receipts and outgoing payments, with one grant admitted per refusal. No elapsed flight time enters the inference. A single catcher with no signal needs two grants to finish its turn after commissioning. An extra arrival saves one. The six published prices therefore sum to ten for a two-grant science shot. This total reveals the budget. The distribution over catchers identifies the sources when compared across rounds.

The [forecast](identify.py) uses the earlier 4,374 single-release notebooks. Each supplies the exit and the doors left for the next release. On all 729 initial ring settings, commissioning puts the ring in one of 320 recurring settings. On each of these the six payments returned by the meters send one grant to every catcher and restore the ring doors. The carried six-grant contribution is therefore measured separately from the mystery pair. The [finite issue-count argument](../LeastAction.lean) and the local door rule justify composition. A legal clearance is independent of the order of eligible payments: its counts are upper bounds for every other legal clearance, and conversely. Each payer therefore uses the same prefix of its own doors. The two extra grants can be settled together or in sequence with identical deposits and final doors.

| Number of mystery rounds | Different price histories still compatible with two or more source pairs |
| --- | ---: |
| 1 | 15 |
| 2 | 210 |
| 3 | 477 |
| 4 | 24 |
| 5 | 0 |

The enumeration covers all 320 × 21 initial setting and fixed-pair combinations. The reader receives the six prices in each round and can use every compatible initial setting. For the native test we ran all 21 pairs on commissioning opening zero and two deliberately hard preparations. The latter have the same first four price vectors. At the fifth, sources 0 and 1 cost **(1, 1, 2, 2, 2, 2)** and two grants at source 1 cost **(2, 1, 2, 1, 2, 2)**. The source labels refer to the ring order in the [physical chart](../books.json.gz). Home 0 is 32670721 and home 1 is 33358336. Five consecutive blank rounds also returned two grants per catcher. All 29 continuous enrollments reproduce on physical collars four and six. Each payment matches a payer and recipient entry. [Native acquisition](acquire.py)

**Changing-source control.** At opening 2, switching the final sources from (0, 0) to (0, 1) leaves every one of the five price vectors unchanged. Identification requires a fixed pair throughout the enrollment. It does not identify arbitrary individual events or prove that the two releases are a bound system.

## What can one catcher establish on its own?

A more limited observation is that a catcher paid its three jobs with **zero** additional grants. On a mystery pair this can occur only at the common source's adjacent catcher. If the two sources are genuinely split, every catcher pays at least one. A zero identifies that particular common-source release even when the source changes between trials. For any specified home, 22 of the 320 recurring door settings give this reading on a single double release. The time guarantee below requires a fixed common source. Simply repeating the test can miss a common source forever: 480 of the 1,920 commissioned setting and common-source combinations have no positive on their entire 20-round repeating door cycle.

A known single release, metered in a separate turn before each mystery pair, removes that ambiguity. Keep the known release at one home for three mystery trials, then advance to the next home around the ring and repeat. In all 1,920 cases the common source's own catcher now pays zero by trial 76. Its address identifies the source. Opening 610 first registers the zero exactly on trial 76 at catcher 32670726. On the same opening the (0, 1) split control never registers zero. A known single on its own cannot cause this reading. [Exact finite forecast](forecast.py) · [Protocol](PLAN.md)

For OW-07, OW-16 and OW-31 this supplies a reusable source identification and a work meter for subsequent comparisons. The exact controls leave exchange phase, the energy required to separate a bound preparation and the origin of the hydrogen interaction open. Run `python3 -IBS read.py` for the complete finite and notebook checks. Run `python -IB acquire.py` with the native dependencies to reproduce both collars.
