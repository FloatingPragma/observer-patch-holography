# Does the released weak pair keep time?

**[Can two holders recognize the transfer on their own?](../row_04/confined_birth/single/README.md)** Two holders compare three successive electric readings on their shared contact. In all 1,230 simulated windows they recover whether charge crossed at the opening, even without knowing how long they waited. Of the 12 archived zeros, three later oscillate because of nearby transfers. The first five readings predict 660 later values. The same rhythm occurs with and without a transfer. A supplied quantum detector can identify the charge with worst predicted error below 0.51%. The rhythm alone cannot identify a particle clock.

The [same-tag interference test](local_clock_fringe/README.md) compares two independent local material hands against the original stock's reunion fringe. The two commissioned holding modes give rates of 8 and 9 in booked exposure units and a work comparison resolves their gap of one. Native quiet return gives a flat fringe. The physical proper-time and rest-energy identification remains open.

The [corrected running-hand replay](local_clock_fringe/CLOCK_AUDIT.md) verifies that both station clocks and the original tagged stock agree through the transfer when the experimental clock lift is active. The [filing audit](CLAUSE_AUDIT.md) records which parts of the official criterion this comparison establishes.

In a continuous exchange comparison the strict birth has no weak beat, even when all 30 internal cell seams are open. A single weak Z reading at launch starts a beat on the isolated seam, with a rate proportional to exchange strength. The exact symmetry argument and both launch outcomes are in the [exchange clock test](exchange_clock/README.md). The [Level 202 observer readout](exchange_clock/LEVEL202_READOUT.md) replicates the formation-initiated separation signal and compares it with the original weak signs and the compact return measured in the LDC. The [repair interference proof](exchange_clock/REPAIR_INTERFERENCE.md) predicts the timed position distribution from the tagged vacancy exchange and reproduces its disappearance when the observer pools the phase-erasure control.


**OpenWave row 3 is open on Reciprocal Seam.** OpenWave asks for a self-starting, frequency-rigid internal oscillation at $\omega=mc^2/\hbar$. Two stations can test for a changing internal phase by comparing the signs on their weak detectors. On the row 4 source the predicted phase reading stayed fixed throughout the available ordinary services. The amplitude seen at a particular station fell and recovered during some contacts. The distinction is observable on the same pair. [Official criterion](https://github.com/openwave-labs/openwave/blob/f953600b2d64c5f720f66837e4ff65dc8207f6ad/MODELS.md#L103) · [Pair persistence and prior controls](../row_04/REVIEW.md) · [Model clock and calibration](../../clocks/UNITS.md)

## What the stations compare

Level 2 stations 166 and 167 recorded a double and a vacancy at their first contact. The v3 strict write made two neighboring weak stocks with the singlet correlation. No initial pulse or choice of a weak sign is needed. Station 166 subsequently encountered a vacant neighbour and a double neighbour. Station 167 subsequently encountered two singly occupied neighbours. All four services took the ordinary quiet branch. Their dependency ranks order the comparisons. Each meter reads an independent copy terminated at the indicated point, so an intermediate reading cannot disturb a later one. The weak meters are additional instruments on the archived preparation. Mutual primary receipts fix the services. [Local write and rule](../../SPEC.md) · [Native Level 2 archive](../../runs/level2-seed2026120113.npz)

Use the aligned native X and Y axes at the first station and the X axis at the second. Each observer records minus one, plus one or zero for an outside-weak result. With $A$ and $B$ the two readings, the two comparisons are $C=-\langle A_X B_X\rangle$ and $S=-\langle A_Y B_X\rangle$. A relative internal turn through angle $\theta$ about weak Z would give $(C,S)=(\cos\theta,\sin\theta)$ on a fully occupied singlet. A single endpoint has equal sign probabilities throughout. A comparison of both records supplies the phase sensitivity.

| Same Level 2 source and meter | Ordinary $(C,S)$ | Supplied positive control $(C,S)$ |
| --- | --- | --- |
| Strict formation, before further contacts | $(1,0)$ | $(1,0)$ |
| Inside 166's service with the vacancy | $(1/2,0)$ | $(1/2,0)$ |
| After the first service | $(1,0)$ | $(0,1)$ |
| Inside 166's service with the double | $(1/2,0)$ | $(0,1/2)$ |
| After the second service | $(1,0)$ | $(−1,0)$ |
| Inside and after each of 167's two single-neighbour services | $(1,0)$ | $(−1,0)$ |

The positive control applies a calibrated quarter-turn to just the first stock after each completed service at that station. Its second setting was detectable on the very same preparations and services. Replacing the singlet with independent stocks with its original single-station probabilities yields $(0,0)$ at every cut. Both controls retain the same local three-outcome meters. The positive control is an added drive. Counts in the [receipt](release-clock.json) are seeded simulated draws, 1,024 independent preparations per setting. At the two mixed-load writes, 510 and 496 of 1,024 X/X comparisons yielded opposite signs. All remaining outcomes had the first stock outside the weak aperture. After either completed service all 1,024 were opposite. The receipt retains both sites’ signed counts including every outside result.

## Why attenuation and phase are different here

The exact check extracts the local channel at the native quiet write. For each basis value $e$ of the neighboring stock, and either order of the two input sites, it groups the written amplitudes by the unread collar and the code at the other site. If these matrices are $K_i$, the channel seen at the selected site is

$$
\sum_i K_i A K_i^\dagger
    = q\, V A V^\dagger+(1-q)\operatorname{tr}(A)|e\rangle\langle e|.
$$

Here $V$ embeds the two weak levels in the seven-level port and $A$ is any weak operator. Testing all four matrix units includes both coherences and extends to a weak stock correlated with a spectator. At the home site $q=1/2$ for a vacancy or a double and $q=1$ for a single. Reading the servicing peer instead gives the complementary transfer weight. For a singly occupied neighbour, the source's write acts identically on the two code labels in each coin component, so its reference can also stay entangled. The ordinary coarse guard passes the quiet sector. The unobserved service then applies the inverse, restoring the full input. [Exact channel calculation](release_clock.py) · [All 49 native write columns and quiet guard](../row_04/exact_release.py) · [Quiet restoration with spectator](../row_04/WeakRelease.lean)

The two-stock singlet factor at birth follows from the strict write at the archived orientation. Conditioning on both endpoints actually reporting weak, the entire $3\times3$ tensor of signed X, Y and Z correlations is $-I_3$ at every tested cut. The one-site sign means vanish. At a mixed-load write the unconditional signal has half the amplitude because either the weak stock or its nonweak neighbour can occupy the home port. Dividing by the measured two-weak probability recovers the same direction. An independently prepared quarter-turn gives a nonzero sine reading at full occupation. This resolves a moving tag and a changing *relative* weak phase in this instrument.

| Tested material history | Pair addresses | Later ordinary services |
| --- | --- | --- |
| Level 1, 80-owner sphere | 10 and 11 | 1 |
| Level 2, 320-owner sphere | 166 and 167 | 4 |
| Level 202, certified core | 1597149965 and 1597149967, native address offsets | 4 |

Level 1 uses the formation with the most later contacts on this preparation, breaking ties by address. The known Level 2 row 4 example exposes both kinds of mixed-load write. Level 202 uses the first previously selected four-contact row 2 source. Its first ordinary contact again halves the unconditioned phase readout during the write. All three completed histories return $(1,0)$. The small archives and Level 202 data release have separate seeds. Six native Level 202 station rows in the [input](level202-contacts.json) carry the two endpoints and all their neighbours. The replay checks both receipt copies for each admitted contact, including enrollment, status, loads and order. [Independent Level 202 selection](../row_02/README.md) · [Earlier in-contact Z-position test](../row_02/staged_motion.py)

## What this establishes for row 3

A relative precession that changed these endpoint sign probabilities at a sampled cut would have been observable. The stage and inverse are discrete specified operations. A completed identity alone allows unobserved motion within a service. The intermediate test covers the actual written cut too. A common phase of the whole pair cancels from every single-copy probability, and a common weak rotation also preserves the singlet. Other sub-service dynamics or different clock observables remain distinct hypotheses.

The registered port-zero material hand accumulates phase during booked exposures and parks during primary staging. Both formed and held stocks gave the same booked hand gap. The clock work here produces no independent proper-time interval, free weak oscillation frequency or rest-energy reading for the excitation. The Lorentz-module theorem gives rest-phase rate for an assigned four-momentum and frame. Its application to this pair needs the source's own clock phase on measured proper time and an independently measured rest energy in compatible units. The exact finite phase result establishes no estimate of $m$, in either native or SI units. [Booked clock and comparison stocks](../../clocks/UNITS.md) · [Rest-phase derivative and its hypotheses](../../../../../Lean/Geometry/InternalClockRestFrequency.lean) · [Rest-energy experiments](../row_02/README.md)

## Reproduction

From the research repository root, use its Python environment with NumPy and SymPy. The default replay needs the bundled Level 1, Level 2 and compact Level 202 inputs. The optional full-data check re-extracts the compact records from the four checksummed material files at Level 202.

```sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_03.release_clock --verify
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_03.release_clock --verify --level202-material /path/to/l202
```

The finite expectation values follow from the write and fixed meters. Sampling uncertainty applies to the saved simulated counts. For all reported X/X and Y/X means together, with $M$ comparisons and $N=1024$ independent copies per setting, the union of the two-sided Hoeffding bounds for signed products gives halfwidth $\sqrt{2\log(2M/0.01)/N}$ at 99% coverage. This research analysis uses previously known contact histories and finite quiet-restoration results. The exact checks and new control panels are retrospective. No upstream confirmatory registration is claimed.

The PCG64 stream and the original nine pointer outcomes determine each draw once the binomial proposal arithmetic is specified. At the second nonempty bin in the first Level 1 Y/X panel, 770 repetitions remain and the conditional probability is one third. In binary64, separately rounded multiplication and addition give a proposal centre just below 257. One rounding of the product of 771 and the same binary64 probability gives exactly 257. These choices give counts of 249 and 250 on the same stream. The [clock sampler](clock_draws.py) specifies the latter centre, retains the original probabilities, and reproduces all 126 histograms in the archived receipt. The counts establish compatibility with this arithmetic. They do not identify the compiler or CPU used at acquisition.
