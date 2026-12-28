# Four returns during one flight

**A single release from 1357 returns four times to station 1712. The same downstream observer receives the fourth mark before or after a fixed independent pilot, depending only on the initial door at the emitter. Either flight saves exactly one local grant on the same witnessed task.** The experiment times a recurring visit during one excursion. A change of optical carrier frequency would need a phase-sensitive response of that excitation. [Plan and source selection](PLAN.md) · [Native books](books.json.gz)

## 2a and 2b · Two clocks follow the same unit

Release one extra unit at 1357 on primary opening 42 of the [exchange circuit](../exchange/README.md). Every working station has one resident except the empty terminal 1765 and its empty payee 1674. Until the terminal, a single extra unit enables exactly one next debit. The sender’s book and the recipient’s book match on every contact of both solo flights. Returns to previously visited stations need no new source unit or outside funding. All source marks were off.

With the reporting clock at 1712, observer 1353 reads its latest credit on four successive receipts. Launch door 0 gives **0, 1, 2, 3**. Door 1 gives **0, 1, 2, 2**. Extrapolating one tick per visit from the first three readings fails on the fourth in the second preparation. Both clocks here advance when the **same** unit visits them. An independent clock comparison is therefore important.

On both flights, the fourth visit to 1712 subsequently sends the same unit down **1712 → 1761 → 1766 → 1765**, carrying 1712’s mark **4**. In a matched copy, 1765 occupies the receiving clock slot. All physical ticket words agree between the two reporter placements. The fourth mark at 1765 dates a different event from the fourth receipt at 1353.

An independent probe can also recover the launch setting after the original unit has been captured. A relay outside the circulation loop gives the same answer after a local source-off calibration. [Two route witnesses](which_path/README.md)

## A separately funded clock comparison and work standard

Send one reference unit down a simple corridor to 1765 through payer 1788. Its route shares only 1765 with the science flight. The last science payer is 1766. The corridor and its hands stay fixed while the reference source occupies a selected starting point. The terminal reads both payers on **its own credits 1 and 2**. The reference alone gives mark 0. The science unit alone gives mark 4. Their disjoint solo books reproduce all preterminal words of the joint runs.

| Reference corridor in paid contacts | 1765’s first payer, launch door 0 | 1765’s first payer, launch door 1 |
| ---: | --- | --- |
| 54 | Reference | Reference |
| 58 | Reference | Science |
| 60 | Reference | Science |
| 64 | Science | Science |

Whenever science arrives first, 1765’s two latest marks from 1712 are 4, 4. Whenever the reference arrives first, they are 0, 4. The solo science routes to 1765 contain 62 and 56 payments respectively. The numbers of paid contacts specify the guides. The table itself uses the order of two distinguishable receipts without a shared clock zero or a conversion to seconds.

After two deposits, 1765 pays 1674 once. The payee confirms the task on its first credit. Each solo deposit leaves 1765 with one resident and no issue. Removing the pilot and giving 1765 one local unit reproduces the task for either science source setting. With both releases off, one local unit buys no task and two buy one. Thus both science units have the same one-unit replacement price on this detector.

**What the frequency comparison tests.** Suppose the four ticks are four cycles of a common oscillator whose frequency depends only on that measured price. If launch phase and launch-to-pilot synchronization agree, the clock couples to the same cycle in each run, and the final three contacts give the same calibrated delay, the fourth mark should arrive on the same side of a fixed pilot. Two independent pilot lengths give the opposite ordering. A route-dependent recurrence explains all the books. The source supplies the initial door and guides, and the final three contacts have a common native itinerary. Their physical delay, an electromagnetic phase at launch and a conversion between this price and physical energy remain uncalibrated. The data give neither a photon frequency in hertz nor a measurement of Planck’s constant.

The experiment used 26 preparations at each of two reporting placements on physical collars 12 and 13. Only the enrolled sources can initiate traffic. All active contacts stay inside both collars, giving the stated prefixes on this preparation of the complete Level 202 sphere. No ordinary settled cosmological opening or common proper-time calibration is assumed. Run `python3 -IBS read.py` to verify the books and `python3 -IB acquire.py` to repeat the native measurements.

## Measuring the interval between returns

On matched releases, we sampled the **first** and **fourth** clock marks at the same gate. Turning 1761’s initial door for the early sample preserves every science contact through the first 1712→1761 payment. The first and fourth samples then traverse exactly the same three-contact route from 1712 to the terminal. Both inputs still fund one verified task. [Follow-up plan](INTERVAL_PLAN.md) · [48 additional preparations](interval.json.gz)

Reverse only the order in which 1765 books arrivals from different sides in one intake. On each sample a unique tested pilot length exchanges the first payer under this reversal. On shorter and longer controls the first payer is unchanged. The terminal reads **1712’s mark 1 or 4** from the science arrival. Its first report switches between that value and zero at the tie. The [reader](read_interval.py) checks every ticket of both routes, the unchanged contact history up to the sampled visit, and the payee’s receipt.

| Launch door | Same-intake pilot length for mark 1 | Same-intake pilot length for mark 4 | Difference in pilot contacts |
| ---: | ---: | ---: | ---: |
| 0 | 8 | 62 | 54 |
| 1 | 6 | 56 | 50 |

If elapsed pilot time is linear in its contact count, the three intervals between successive marks average **18** or **50/3** pilot units, at the same measured work price. The ratio of average return rates is **27/25**. This comparison eliminates the phase at launch. Reading it as a comparison of constant physical frequencies requires the same phase marker on successive visits, a stable launch protocol and a stable travel delay along the common output path.

There is also a weaker calibration that would decide equality of the two mean return periods. Let \(T(n)\) be the independently measured elapsed time to deliver the length-\(n\) pilot relative to the release, on a common clock. With the same output delay, the periods differ exactly when \(T(62)-T(56)\ne T(8)-T(6)\). Monotonicity alone permits equality. For example, elapsed times 6, 8, 56 and 58 at lengths 6, 8, 56 and 62 give an interval of 50 on each launch door. The four same-intake measurements specify which transit-time increments need an independent comparison. Run `python3 -IBS read_interval.py` and `python3 -IB interval.py` for the follow-up.

### A held guide aligns the first marks

Keep two near-source guide doors in new positions throughout this comparison. Within each sampling setup **only 1357’s launch door changes**. Both first marks now tie the **same length-6 pilot**. With the **same length-58 pilot**, the fourth mark lands after the reference on launch door 0 and before it on door 1, under both terminal priorities. The fourth-mark ties occur at lengths **60 and 56**, respectively. Every joint run again pays 1674 once. [Predictions registered before acquisition](INTERVAL_PLAN.md) · [40 held preparations](held.json.gz)

The common first tie means the ordering of the mean intervals between marks 1 and 4 requires no linear conversion from contact count to time. If the elapsed reference interval from the length-6 to the length-58 pilot is reproducible across the matched copies, it falls inside the three returns on door 0 and exceeds them on door 1. This uses the same launch-to-reference synchronization for each door's early and late samples, a stable delay from the sampled visit through the common final contacts, and a receiver that resolves the ordering. For a continuous-time interpretation one must also bound any difference hidden within the first same-intake window. The returned marks count actual visits. Interpreting their spacing as optical frequency further requires independent evidence that visits select successive equal phases of the same excitation and that the measured task price represents its energy. Run `python3 -IBS read_interval.py` to verify both guides and `python3 -IB interval.py --held` to repeat the held acquisitions on both collars.
