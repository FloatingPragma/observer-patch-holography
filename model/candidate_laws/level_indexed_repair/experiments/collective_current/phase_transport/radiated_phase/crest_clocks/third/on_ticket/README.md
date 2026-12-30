# Can two observers keep time on the same travelling signal?

**One of nine clock pairs fits the complete calibration record.** It also fits eleven further uninterrupted records. Holding the selected clocks fixed still allows **two different travel times for every tagged payment**. Counting ordinary payments between the observers predicts which one carries the reply. This separates a successful clock transfer from the remaining distance calibration. [Replay on the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=crest-contact-clock) · [Plan and successive tests](PLAN.md) · [Checks](common.py)

## 2a · Time a report and price the same arrival

On a bounded Level 202 [three-crest train](../README.md), F (62737) counts receipts from 63112. A complete intake has one receipt from each of its three neighbours before its next issue. After tick 7 F labels the first two complete intakes. Its neighbour R (62742) reads the request on the next directed payment from F. R labels its answer immediately or after two subsequent receipts from 62741. The latter wait includes one full pilot interval. The writer has no source-setting input. The launch is delayed as in the [independent purchase](../buyer/README.md), with traffic radius 52 and outer windows 55 and 59 under opposite service orders.

| Last source spacing | F intake ticks | R receipts from F, by ordinal | Prompt returns on F's 63112 clock | Longer wait on that clock | Longer wait by ordinal from R |
|---|---|---|---|---|---|
| Short | 8, 10 | 8, 10 | 9, 11 | 9, 12 | 10, 12 |
| Long | 8, 12 | 8, 12 | 9, 13 | 10, 14 | 10, 14 |

These are two different questions. Counting receipts from 63112 gives the tick on which F hears an answer. Counting payments from R identifies the answer itself. The short train's two answers after the longer wait arrive **three** pilot ticks apart, on payments **two** apart. Removing the last path removes the last answer. The blank gives neither answer.

The [writer](acquire.py) uses four supplied label bits. It adds no payment. We match the first directed payment bearing each label at both ends, even if that bit later spreads. Removing the labels restores the complete unmarked direction books at all 17 enrolled stations through settlement. This is a different apparatus from the [paid bursts](../echo/README.md). An earlier [commissioning series](books.json.gz) used specified appointments. Its [reader](read.py) predicted all 178 replies from unmarked journals in 120 trials, including a muted request, a trough and a lost crest.

The [blinded transfer](transfer.json.gz) tested a prediction from those first runs. For request number **k** from F to R, the answer rides payment **k+1** from R to F if prompt, or **k+n** when R requires n later pilot receipts for n = 2, 3, 4. In 216 histories at radii 48, 56 and 60, this predicted **208 of 208** replies, 52 per setting. Of 18 distinct full launches, 16 gave both expected crests. Spacing six at radius 48 missed the last crest on both windows. All first-two controls gave just one answer and all blanks gave none. The waits reuse launches, so these are exact finite checks, with no sampling error estimate for other launches.

At either spacing, the unmarked prefix also matches the independent buyer through F's issuing turn at the final crest. **62832 saves one grant** for a specified return to F. Withholding the F→62832 payment removes the saving. A replacement grant restores it. This prices a local job. Identifying that price with photon energy, or the prepared train with a self-starting matter clock, needs further evidence.

## 2b · Which clocks can the observers use together?

Require each observer to count receipts from one fixed neighbour. On the complete short launch in window 55, only **63112 at F and F at R** admit positive constant periods respecting every recorded order and internal message among the 17 stations. The latter clock includes the science requests. The separate 62741 pilot still controls the wait. The first 88 half-visits define the laboratory cut for follow-ups. They supply no duration.

[The finite test](chronology.py) dates F tick i by i and R tick j by b + jt. For each tick keep the latest tick of the other clock in its causal past. An F tick i preceding R tick j gives i − jt < b. An R tick k preceding F tick h gives b < h − kt. Compare every lower bound with every upper bound. These inequalities suffice because on a finite acyclic order, strictly ordered anchors extend to all remaining events. Propagate the latest anchored predecessor forward, adding a sufficiently small positive increment on every edge. Unanchored initial events can start arbitrarily early. The order contains local sequences and matched issues before receipts within the panel. Adding unseen witnesses could tighten it.

On the calibration record the R period t lies strictly between 271/272 and 272/271 in F units. Requiring a common offset and rate on **all twelve** settings gives **272/273 < t < 282/281**. The choice t = 1, b = 1/2 works even allowing a minimum crossing time of 1/8 on the F–R link. These are possible clock descriptions of the same partial orders. The orders leave the phase and rate underdetermined. An invasive purchase of 48 grants at F after the reports makes this pair incompatible with *any* constant periods on that continuation. Time the original run and price the copies separately.

**Scope of the 17 books.** [Adding 63116 and 63119](outside/README.md) reverses the order twice on the short train in window 55. Uniform clocks at F and R cannot fit that wider record. The following timing bounds use the original panel. R and the buyer can still compare uniform clocks across the wider records.

### Exactly which travel times fit?

**In F periods, the possible positive durations x outward and y back are exactly x + y < 1.** Assume each direction takes a fixed time on tagged transmissions, including both waits and spacings. Leave the wait between receipt and reply free within the observed order. Other payments can have different durations. This result concerns the 17 enrolled books and affine pilot times.

* **Necessity.** On the short prompt train F sends after its ticks 8 and 10. The requests themselves are R ticks 8 and 10. Therefore R8 > 8 + x and R10 > 10 + x. Uniform R periods put R9 at their arithmetic mean, hence R9 > 9 + x, regardless of the rate or offset relative to F. R issues its first reply after R9. F receives it before F10. Thus 9 + x + y < 10. [The reader](common.py) checks those four order comparisons and the matched messages on both windows.
* **Sufficiency.** Set the period ratio to one. For x = y = 1/8 and offset 1/2 the reader checks an ordered extension on every one of the 16 nonblank marked histories through settlement. In each F period the only pinned phases are 0 (F tick), 3/8 (tagged F dispatch), 4/8 (R tick, including a tagged request), 5/8 (tagged R reply) and 6/8 (its receipt). All pinned paths have positive slack. For any positive x, y with x + y < 1, choose x < b < 1 − y and 0 < e < 1 − b − y. Replace those phases by **0, b − x, b, b + e, b + e + y**. Interpolate strictly increasingly between them and repeat each period. Every local order and every matched precedence survives. The two durations become x and y, on all copies with the same calibration. We can even use one timeline for both wait policies on each unmarked history. Two replies can leave in the same R tick. For the joint check, the reader moves only the slower policy’s reply issue and receipt an extra 1/16 later in the reference assignment. Under interpolation give those two events an extra positive shift smaller than both y and 1 − b − e − y. This preserves their order relative to every other phase and keeps the same travel time. The [independent phase test](phase_window/README.md) even holds the dates of neighbouring payments fixed for two reciprocal choices.

If travel is reciprocal, **every duration strictly between zero and half a period works**. With a supplied speed c, half the travel-only round trip gives a radar distance strictly below c times half an F period. There is no positive lower bound from these observations. An independent within-tick reading could narrow the interval.

[A joint check on all four waits](DELAY.md) rules out assigning one fixed reply phase to each wait policy. One bit in R's own book suffices for a consistent two-phase description on all 44 underlying records. The same calculation gives the exact range of the two phases and both flight times. In ten periods [both buyer legs fit between two returns](DELAY.md#a-stricter-test-with-the-buyer). At the half-period offset a common duration for tagged and buyer legs must be below one sixth of a period. Every shorter positive duration works.

In contrast, giving **every** F→R payment a common transit time fails even with the offset and rate free. In window 55, dispatches 91, 92 and 93 follow respectively 91, 91 and 93 pilot receipts. Subtract the dispatch ordinal from each possible dispatch time. The signs must be positive, negative, positive. Constant transit to R's numbered receipt would make this difference affine in the ordinal, which forbids those three signs. Window 59 repeats the test at 107–109. This excludes a uniform delay for this service, leaving other signal definitions available.

## Work distance, information and a gravity test

After both answers, fork identical copies. Give one station N grants and count extra issues at another through settlement relative to the zero purchase. With C(i,j) the extra issues at j after buying at i, use the [work ruler](../../../../../../source_cone_geometry/free_release/natural_probe/source_memory/endpoints/held_motion/live_ruler/read.py) with squared separation (C(i,i)+C(j,j)−C(i,j)−C(j,i))/(3N). For the same F–R leg at N = 96, change only who can spend during the survey.

| Spending boundary | Squared work distance |
|---|---:|
| F and R only | 1/2 |
| Both and their direct neighbours | 19/32 |
| Full window | 193/288 |

Both windows agree. The first two purchases repeat at N = 384 with 1/2 and 77/128. The [restricted surveys](aperture.json.gz) preserve the prompt or delayed reply prefix. The full-window purchases use the delayed replies. Transferring the full-window conversion to the pair alone would multiply an inferred duration by √(144/193), about 0.864. A rounded single period could hide that error. This tests the boundary dependence seen at [1950](../../../../../../particle_identification/photon/three_flights/pilot/radar/source/retained/common_clock/README.md).

In the [unmarked books](survey.json.gz), the spacings first differ at **F entry 55 and R entry 54**, before the final request would be sent. Each observer can distinguish the choice without ink. With equal source weights they share **one bit total**. Without the last path the same books carry zero information about that choice. Yet all six squared work distances among 64157, 62751, F and R agree exactly across the preparations at fixed window and dose, both 48 and 96. Their Gram matrices are positive definite. The instrument resolves a different shape when the window changes.

Consequently any fixed area and volume computed solely from those six lengths are constant on this menu. Change the short fraction p around 1/4. The shared information derivative is log(3) nats per unit p, while the area derivative is zero. **No finite area coefficient cancels that change.** At equal weights the derivative vanishes and gives no such test. This excludes using that source information and that work area together in an exact stationary balance for this variation. The [gravity implication](../../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SharedRecordGravity.lean) needs the entropy and proper area of the same physical ball at fixed volume on an admissible variation. The mixing weights are supplied, and neither equilibrium nor that identification follows here. No gravitational acceleration or coupling is inferred.

The [joint clock and wait test](waits/README.md) adds the observed buyer loop and compares the same travel conversion against the trips at 1950. Fitting one wait per laboratory leaves the travel conversion undetermined by those trip totals.

### Reproduce

Run `python3 -IBS read.py` and `python3 -IBS common.py`. In the law's NumPy environment run `python -IB` on each of [acquire.py](acquire.py), [survey.py](survey.py), [transfer.py](transfer.py), [aperture.py](aperture.py) and [the buyer](../buyer/acquire.py) to compare native output with the stored records. The paired trials establish clock and detector prerequisites for OW-03 and OW-29 and test one proposed premise for OW-26.

[Departure between two ordinary payments](phase_window/README.md) gives the sharp open interval (0, 1/2) for a common tagged duration on the equal-rate clocks with half-period offset. The 1/8 and 1/4 accounts can keep every other date fixed outside the tagged endpoints at F.

[A second exchange before the closing tick](phase_window/FOUR.md) tests a common work conversion on the ordinary payments alongside the tags.
