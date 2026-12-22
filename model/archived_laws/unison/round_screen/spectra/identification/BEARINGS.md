# Can three homes identify a pulse without its starting signal?

**2a · Source and age.** From 32 consecutive readings at each of
its own three corners, each home recovers the launch corner, sign
and number of active intervals since emission in all six selected
trials. Each predicts the next eight readings at both other homes
with relative error below 0.77%. The homes share a response
calibration. Unison Arc is the reference law. The final law has
not been found.

[Reader](bearings.py) · [Results](bearings.json) ·
[Collider replay](beacon_replay.py) · [Input manifest](beacons.json) ·
[Extracts](beacons.npz) · [Controls](test_bearings.py)

## What the homes receive

These eight new level 3 settlements use the
[Collider Arc kernel](https://github.com/muellerberndt/large-defect-collider/tree/1510d6f5e11f963990f80451bf813f30eab4ccac).
All eight settled by repair. The Collider checked the two end
receipts and all active readings against fresh replays. The
[Python delivery reader](../../receive.py) checked the records at
homes 0, 15 and 1279. All three received the same active commitment
in each settlement. Each detector uses just its own three local
rate columns, in the order below.

| Home | Corners | Selected excerpt begins at write |
| ---: | --- | ---: |
| 0 | 0, 166, 163 | 65 |
| 15 | 415, 408, 406 | 73 |
| 1279 | 603, 604, 605 | 81 |

The input manifest binds the seed, booking, file hashes, active
and local commitments, receipts and SHA-256 of each extract. The
extracts keep the first 128 active readings or the whole record if
shorter. The ages in the table below are each home's inferred
elapsed count at the start of its own excerpt. A positive or
negative impulse has magnitude $2^{18}$. Corner 603 is local to home
1279. Of 18 station decisions, 17 concern a remote launch.

| Seed | Writes | Opening | Signed corner | Ages at 0, 15, 1279 |
| ---: | ---: | ---: | --- | --- |
| 62031 | 438 | 7 | +93 | 58, 66, 74 |
| 62032 | 120 | 11 | −205 | 54, 62, 70 |
| 62033 | 540 | 3 | +308 | 62, 70, 78 |
| 62034 | 228 | 17 | −419 | 48, 56, 64 |
| 62035 | 135 | 5 | −511 | 60, 68, 76 |
| 62036 | 159 | 13 | +603 | 52, 60, 68 |
| 62037 | 217 | — | silent | no signal |
| 62038 | 237 | — | silent | no signal |

## How to locate a pulse

Freeze the [single settlement response](SINGLE.md) from the original
level 3 launch of seed 1804, homes 0 and 1279. Its run manifest has
SHA-256 `6ab1bb7427de80cc02afb685a51916252eeb505e809931b1df8eaef32314a904`
in the [pulse release](FLIGHT.md#replay). This uses the declared
contact symmetries. It needs no quiet twin or supplied round chart.
Propagate the transposed response from each local corner. The three
columns give local waveforms for any of the 642 launch sites.

Allow one unknown impulse. For the whole prefix, search every
possible opening from its start. For an undated 32-sample excerpt,
search every lag from 0 to 96 at its start. For each template fit
any signed multiplier by projection. A peak absolute reading below
512 gives silence. Require a residual norm at most 10% of the
observation norm and a [stability radius](RANGING.md#search-without-a-list-of-relay-stations)
above $10^{-9}$ times that norm to distinguish the best template.
The radius is half the difference between the two smallest distances,
including silence. It concerns a fixed calibration and fixed cut.
The reader receives no seed, launch record, remote readings or
excerpt date. The active order and consecutiveness of the samples
are known.

All 18 complete prefix decisions recover the opening, corner and
sign. Relative waveform errors are below 0.43%. Give home 0 only
its first corner and every launched trial remains unresolved.
For the selected undated excerpts, use the inferred age plus 32,
the fitted amplitude and the inferred corner to predict the next
eight samples at each station. Compare at the corresponding writes
after the prediction. Errors are Euclidean norms over the 24 held
entries divided by the norm of the measured entries there. These
are retrospective tests. The selected excerpts and the additional
controls were analysed after recording.

## Where the reader fails

Sweep every 32-sample window of every extract with an independent
implementation using normalized correlations. Windows overlap
heavily. Their counts describe this archive and give no confidence
level for future trials.

* The six launched trials give 1,572 windows starting at or after
  launch. The original search dates 1,562 correctly and misses ten.
  Of the 150 windows beginning before launch it accepts 35, all with
  false dates. A negative starting age is absent from the dictionary.
* Add 31 earlier starts by prepending zeros to the predicted impulse
  response. The extended search accepts 1,680 of 1,722 windows with
  one wrong answer. At home 0 on seed 62033 starting at write 7,
  the fit selects corner 463 at opening 12. Its residual norm is
  70.49 against 70.65 for the actual corner 308 at opening 3.
* Require the stability radius to exceed the fitted residual norm.
  Equivalently, the second distance must exceed three times the
  first. This tests separation at the scale of the observed misfit.
  It supplies no bound on future noise. The rule keeps 1,649
  decisions. Retry unresolved cases with eight more samples where
  available, using the same rule and the longer templates. This
  resolves 1,703 correctly, with 19 still unresolved. All 582
  silent windows stay silent throughout.

## 2b · What the common bearings describe

Form a row for each corner from the three eigenvectors immediately
above the lowest mode of the symmetric response and normalize to
unit length. Inner products are invariant under any common change
of orthonormal basis in this band. Among the twelve five-contact
corners each sorted row of inner products agrees with one opposite,
five each at $\pm1/\sqrt5$ and itself to within $10^{-12}$.
The contact symmetries used for fitting already favour that result.

For the [earlier echo stations](SINGLE.md) add the two endpoint
directions of each antenna and normalize. Stacking the resulting
six midpoints gives smallest singular value below $10^{-12}$.
Stack the six launch directions inferred separately at each home
here and the three singular values are about 1.805, 1.318 and
1.002. They span three axes in this representation. Every direction
still lies on a two-dimensional surface. The data establish neither
an independent radial coordinate nor a trajectory through a volume.

The age measures active intervals in the calibrated pulse response.
A missing sample, a changed waveform or a second simultaneous source
can invalidate this interpretation. Independent clock transport,
proper time, particle identity and rest mass remain open.

## Replay

From the repository root, recompute the decisions from the deposited
extracts. To regenerate all records, use the linked Collider commit
in a clean checkout and a fresh output directory. The receiver check
requires the commitments of these exact runs.

The [compression note](LOCAL_CLOCK.md#replay) also applies to
the beacon and ring archives. The manifest binds the compressed
files as well as the readings.

~~~sh
p=model.candidate_laws.unison.round_screen.spectra.identification
python -B -m "$p.bearings" bearings.json
python -B -m "$p.beacon_replay" OUTPUT --collider LDC
python -B -c "from $p.bearings import histories; from pathlib import Path; print(len(list(histories(Path('OUTPUT')))))"
~~~
