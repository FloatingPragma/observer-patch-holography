# Unison Dwell

**The same observers can see a transfer in both the load ledger and a signed meter.** On sixteen fully settled Counter spheres the rates, positions and hand signs resolve local clock variation. The signed load differences show no preference for the slower hand. The tested extra optical frequency fails to transfer to the larger spheres. There is no identified Standard Model particle, physical de Sitter scale or gravitational coupling here.

Start with the **[research guide](GUIDE.md)** for the ten premises, the 31 physical tests and the lessons from [Unison Arc](../unison/round_screen/README.md), [Rise](../unison_rise/README.md) and this experiment. Arc remains the reference. Counter is the finite-controller variant tested here.

[Experiment order](PLAN.md) · [First 48 recordings](records/) · [Manifest](manifest.json) · [Eight further recordings](repeat/) · [Second manifest](repeat.json) · [Replay](verify.py) · [Limits on the geometry](LIFT.md)

**New results.** [Two readings of one boundary](BOUNDARY.md) resolve a shared local pattern. In the [first arrival test](ARRIVAL.md) all measured transfers help predict rates beyond their endpoints. The [last fair signs alone](ECHO.md) leave that signal unresolved. [A local wave limit](PATCH.md) proves a 2+1D description for a specified family of measurements on the growing spheres. It gives a separate conditional quantum reconstruction.

**Long histories.** [Duration](DURATION.md) bounds the chance of settling too early for any prescribed subquadratic number of writes in the edge subdivision. [Saturation](SATURATION.md) shows that late Counter shares approach one half, including at the last write in probability. [Unison Tide](../unison_tide/README.md) tests a different memory on sixteen new spheres. [Download the 56 Dwell-family settlements](https://floatingpragma.ai/experiments/lss202-data.html#data-dwell).

## 1 · One additional decision

Keep Arc's fair pair service, randomized opening, monitored pin and edges, actual stop, copied commitments and seals. No external launch. In the first variant a corner reserves half the next exposure if the last measured rate reached twice its additive meter error. The later variants change how that decision enters the clock and motion. The first decision is free of any reservation. Each home records the decisions at its three corners. The controls use independent bookings. This threshold, allocation rule and the supplied round chart are design choices.

| Version | Small spheres | What the experiment settles |
|---|---:|---|
| [Dwell](law.py) | 8 | Slowing links and hands leaves the uniform oscillator untouched. A single clock conversion fails with that standard. |
| Fixed reference | 8 | Disable the feedback. Keep the decision column. This checks active Arc measurements. The journal format and delivery hand are different. |
| [Action](ACTION.md) | 8 | Weight all coherent local terms by the available share. Rate forecasts and hand signs prefer the common coupling to the fixed control. The extra spatial curvature term for conformal coupling is missing. |
| [Conformal](curvature.py) | 8 | Include that term with its theoretical coefficient. Its quadratic form has a negative direction on 340 of 358 Level 2 writes. This calculation uses coefficients recovered from the records. |
| [Reserve](RESERVE.md) | 8 | A local average with memory guarantees positivity. This introduces one real share reconstructed at each corner from the public past. Its variation becomes small as the mesh refines at fixed optical duration from opening. |
| [Counter](COUNTER.md) | 8 + 8 | A finite count replaces the real share. The first eight favour the local prediction over the mean plus dipole. A further eight test both motion equations and the hand. Frozen positivity holds at every level. [Arbitrary switching can amplify a mode](COUNTER_BOUND.md). |

Every sphere settled. The 56 records contain 2,493 active writes per source when summed across trials and 1,484 strict repairs in total. The first 48 account for 2,171 writes and 1,275 strict repairs. Each run has its own clocks. L1 means 80 homes and L2 means 320. Commitments at homes 0 and 79 or 0 and 319 gave matching active digests on each trial. Calls to the disabled control, new couplings and trials belong to this Python candidate. It has no public Collider kernel.

**What survives a law change.** Every coherent correction is a local position or momentum shear at a fixed earlier decision. The additional step uses previous neighbour records. The common signal cancels in the simultaneous comparator difference. Thus the iid fair signs and the [load termination argument](../unison/PREMISES.md) survive in exact arithmetic. Condition on the same signs and priorities when comparing legal disjoint service orders. Every pass compares forward and reverse service, and every receiver checks the recorded splits. A floating tie aborts. Every decision is predictable from the earlier rate records and the public calibration. This gives a way to recompute the control without borrowing another run's noise. No all-orders quantum confluence claim follows just from two schedules.

## 2a · Predictions an observer can check

On Action, 80-home rate data selected the half share from twenty values. It predicted 7,558 hand signs on different 320-home trials with Brier loss 0.12448. Even the best constant speed on the test set gave 0.13507. [The single-home check](LOCAL.md) is weaker. The share preferred by early signs at home 0 failed a directional motion test. The declared half share was compatible with both instruments.

On Reserve, a [round 2+1 scalar comparison](SPECTRUM.md) with a predictable mean clock gives close log scores for nine angular rate components. A common extra rest gap is unresolved. This test uses the measured rates and the actual transfers. The mode basis, gain, ordering of the coherent strokes and per-write meter errors are supplied. There is no reconstruction of every observable. Applying the [Arc latitude construction](../unison/round_screen/LATITUDE.md) would first require the corresponding positive-frequency ordered correlations on this changed instrument. The Arc two-channel estimates are not measurements on Reserve.

On the first eight [Counter](COUNTER.md) trials, the first rates agree with the prescribed opening scale. The [maximum-randomness result](OPENING.md) needs explicit budgets for this projection. A [finite quantum approximation](MEMORY.md) covers the binned journal through 256 writes or stop. Rounding the eight histories preserved 117,240 comparison signs and 39,660 decisions. These are continuing experiments with different capabilities from Arc.

On the [next eight](BOUNDARY.md), the common local variation is compatible with amplitudes 0.625 to 1.400 on the simultaneous test grid. A purely spatial mean fails on each detector. The fit permits different gains too. The [conditional position likelihood](POSITIONS.md) on the earlier eight finds weak sensitivity to the specific curvature term.

## 2b · Which gravitational inference remains open?

The [four-outcome comparison](MOTIF.md) supplies a coarse entropy identity. On the **same eight Counter histories**, the [signed source test](SOURCE.md) finds 12 outside transfers in 36 qualifying cases. Their signed response favours the prescribed gain over zero by 2.25 nats. A second estimate without those signs is too noisy to resolve the effect. [Motion](MOTION.md) gives 2,708 slower-hand destinations in 5,385 unequal comparisons. The unchanged comparator prevents a direct feedback bias in that projection.

The [geometric check](LIFT.md) rules out one complete round continuation with universal, stationary, proper hands and exact positive constant curvature. A local static de Sitter patch satisfies the local clock condition. An independently calibrated area at fixed proper volume, stress weighting and a prediction of free motion remain open. No completed gravity or particle row follows from the clock scores.

**SI check.** Under the assigned Planck time per write, the longest sequence covers at most [5.78 × 10⁻²¹ radians of an electron rest phase](RESOLUTION.md) at the central calibration. The particle test needs a different observable or a proved conversion of clocks.

## Replay

From the theory repository root with NumPy, SciPy and pytest, run

~~~sh
p=model.candidate_laws.unison_dwell
root=model/candidate_laws/unison_dwell/records
python3 -B -m "$p.verify"
python3 -B -m "$p.repeat"
python3 -B -m pytest -q model/candidate_laws/unison_dwell/
~~~

The [manifest](manifest.json) SHA-256 is `5e878cef56a37e00c5b3041772ca7f3e458237640e9fd8db681463efb26dcd4f`. Each directory contains the actual compressed journals and meters and the opening and settlement data. Verification reconstructs both deliveries, audits the decisions, checks every active and local commitment, and compares the digests with the analysis. The [second manifest](repeat.json) SHA-256 is `c7a99d4b94b395780791c180c14cf81bf795ac19a0025b6d389608aa032db402`. Add `--regenerate` to each verification command to check both panels on a matching numerical platform. The second command compares complete compressed file digests. Cross-platform differences in individual floating values can change digests. The archival data remain the primary comparison.

To recompute the reports in this directory from the archived trials, run

~~~sh
python3 -B -m "$p.local" "$root" > "$root/../local.json"
python3 -B -m "$p.motif" "$root" > "$root/../motif.json"
python3 -B -m "$p.motif" "$root" --counter > "$root/../counter_motif.json"
python3 -B -m "$p.opening"
for reader in source motion bins resolution
do
  python3 -B -m "$p.$reader" "$root" > "$root/../$reader.json"
done
for reader in read transfer curvature reserve lift spectrum counter
do
  python3 -B -m "$p.$reader" "$root"
done
python3 -B -m "$p.positions"
python3 -B -m "$p.echo" "$root" > "$root/../echo.json"
python3 -B -m "$p.echo" "$root/../repeat" --repeat > "$root/../echo_repeat.json"
for reader in boundary arrival check_arrival
do
  python3 -B -m "$p.$reader" > "$root/../$reader.json"
done
~~~

All experiments use recorded origin writes and actual sign resets. The optical unit is a calibration of the instrument. A seal or delivery is never counted as propagation time.
