# Send the weighed line to a second observer

**From a sharp lower at 1950 or 1938, six charged visits and integer
waits prepare either stationary line of the held cell.** After
release and 64 free sweeps, the receivers at 4137 and 4139 recover
the lower line on more than 38% of the lower launches. They get the
wrong line on fewer than .9%. Misses count. A change to the price
of equal pairs preserves every [short recoil reading](source_push.md)
and reduces correct lower reception to less than 3.7%.

[Setup and detector](send_line.py) · [Records](send_line.json) ·
[Independent calculation](test_send_line.py) · [Collider check](gap.mjs) ·
[Replay](README.md#replay)

## 2a · Use the same settings on both inputs

The [localized colour experiment](../../row_26/central_record.md)
suggests preparing the two signals with a single calendar. The
charged contact has unequal electric prices. Here the registered
waits themselves supply the relative phases. The calibration uses
the [two crossing stops](source_push.md). The launch, flight and
receiver below use no continuously adjustable phase or initial
superposition for the sharp trials.

Keep the Level 4 path, source repair and exterior of that calibration,
seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
The [charge receipt](source_push.json) supplies the path and the four
retained preparation reports. The trials are simulated follow-ups.
Use a booked whole exchange from 1951 to 1950, then to 1938 for
an outer start. The second lower stays home. Keep every electric
write and all fifteen link prices. Count continuing records
including waits from the named start of each operation.

Apply one 1950–1938 contact A, then wait the first listed number
of counts with the exchanges parked. Repeat for the next five
entries. The opposite start uses exactly the same controls.

| f | Lower start | Higher start | Waits in order |
|---:|---|---|---|
| −1 | 1950 | 1938 | 46, 2, 29, 33, 43, 11 |
| −2 | 1938 | 1950 | 46, 2, 29, 33, 43, 11 |
| 0 | 1950 | 1938 | 33, 17, 28, 7, 46, 35 |
| −3 | 1938 | 1950 | 33, 17, 28, 7, 46, 35 |

Finally apply A for the sum of three independent uniform choices
from 0 through 3. Pool all trials. On separate copies continue
holding for 0, 1, 2, 64 or 512 further visits. At f = −1 the
inner charge probabilities stay at .50884055908 and .49115944092
respectively to printed precision. Reversing the detuning exchanges
these readings.

On the flight copies release the four receiving cells together
for 2, 3, 4, 8, 16, 32 or 64 two-count sweeps. Use both unmodified
matchings with the join and donor arm held. No intermediate
measurement or periodic boundary enters. At 4137–4139 run the
six blocks in **reverse order, waits before each contact**, then
read the charge address. An arrival on the side used to launch
the lower line scores lower. The other side scores higher.
Absence scores neither. The two rates in each receipt are in
physical holder order. Both vanish at two sweeps. At three
sweeps both are positive for every input.

## 1 · How the controller selects a stationary line

Use midpoints of the charge estimates t and q. With w = arccos(q)/2,
g = w/√(1+t²) and d = gt, remove a common price. Then

    A = exp(i(gX+dZ)),      W = exp(idZ)

for contact and wait. Search at positive detuning. Reversing d
conjugates both gates by the whole swap. Start on the inner site
and aim for the positive eigenvector of gX+dZ, the lower price.
List the 64³ outputs of three blocks with waits from 0 to 63.
Build the other list by undoing three blocks from the target.
For a unit vector (u,v) use coordinates

    (Re(u* v), Im(u* v), |u|²).

Euclidean distance equals pure-state trace distance by the
two-level sphere identity. Join the closest pair within .0001.
The [test](test_send_line.py) multiplies the individual instructions
and bounds the wrong amplitude below 5 × 10⁻⁶ at the inferred
midpoints. Orthogonality gives the same bound for the other input.
This search uses the calibration before any far probabilities.
There is no assertion of a shortest schedule.

The interval radii are below 1.4 × 10⁻⁸ on t and 1.65 × 10⁻⁷
on q. Since |q| < .003 and |t| < .054 the errors in w, g and d
are below 8.3, 8.5 and 1.6 in units of 10⁻⁸. The direction angle
arctan t changes by at most 1.4 × 10⁻⁸. For a contact use the
generator norm distance, bounded by the w error plus .79 times
the direction error. A wait costs the d error. Sum over six
contacts and at most 166 waits and add half the direction error
for the target. The wrong amplitude stays below 8.4 × 10⁻⁶.

The final random delay leaves the wrong population below
7.1 × 10⁻¹¹ and reduces the off-diagonal by a factor
|cos w cos(2w)|³ < 3 × 10⁻⁸. Trace distance to the chosen
stationary ray is below 8 × 10⁻¹¹. This holds after any number
of further identical holds. An individual launch conditioned
on its random delay has the amplitude bound above.

## 2a · Predict the far charge

Each instruction is symmetric in the sharp basis. Reversing
the order implements the transpose of the preparation. Since
the two target columns are real up to phases, this measures
their populations within the stated controller accuracy.
Use the actual transpose in the prediction.

Propagate the estimated lines with the measured d and g. Both
layers have diagonal electric prices −d,d repeated four times up
to a common term. Add g(I−swap) on each active pair, retaining
the unpaired ends. Use the resulting two turns 64 times. The
error per layer is at most the d error plus twice the g error,
since the active two-order blocks are disjoint. Adding 128 such
bounds, the receiver error, the input direction and the preparation
error gives a probability allowance of .00003. The 16 predictions
agree with the terminal simulations within 3 × 10⁻¹⁰. The stops
were explored on the simulator. The table uses joint probabilities
per launch at the last stop.

| f | Lower sent, lower read | Lower sent, higher read | Higher sent, higher read | Higher sent, lower read |
|---:|---:|---:|---:|---:|
| −1 | .389991 | .007094 | .320951 | .008184 |
| −2 | .389991 | .008185 | .320951 | .007095 |
| 0 | .382957 | .003109 | .249821 | .004267 |
| −3 | .382958 | .004266 | .249822 | .003108 |

* Record the address immediately after the first contact and
  keep both answers. The first transfer probability p differs
  slightly from one half. The two marked mixtures differ by
  1−2p in sharp imbalance. Projecting back on the two designed
  lines contributes a second factor close to 1−2p. The
  [independent projection](test_send_line.py) keeps the actual
  factors. The largest difference of the two far rates between
  starts is below 2 × 10⁻⁹ for the smaller detuning and between
  1.3 and 1.5 × 10⁻⁷ for the larger one.
* Charge .2 radians per active equal pair, with the same labels,
  symmetry, writes and order. Within a held cell the single
  lower always occupies a mixed pair. During free motion only
  the two unpaired ends pay one extra equal price on the second
  matching after common phases are removed. Neither end phase
  reaches the first two middle crossing counts. All four fields
  retain those readings. At 64 sweeps the correct lower rates
  are between .0353 and .0365. The [Collider replay](gap.mjs)
  pays each equal price explicitly.

## 2a · Does the transfer preserve more than the line label?

Use the [six private inputs and odd comparison](../../row_13/move_memory.md)
on the two **starting sites**. These additional trials supply
coherent inputs. Prepare two copies independently given their
inputs and the shared delay choice. Choose the first input
uniformly among the two addresses and equal superpositions with
relative phases ±1 and ±i. Give the second the same or orthogonal
input. Require both arrivals at the last stop. Before any position
record, compare the two complete far cells including their writes
by the odd swap. All failures score zero.

For a fixed common delay let B be the two by two amplitude from
the first cell to the last. The prepared rotations on the right
of B do not change |det B|. Equal inputs never give odd.
Orthogonal inputs give |det B|²/2, including both losses. The
frequencies are .06530561214 for f = −1, −2 and .04896768938
for f = 0, −3. A substitute measuring and rebuilding either
signal from classical data obeys p(orthogonal) ≤ 2 p(equal).
The difference of twice the equal input average and the
orthogonal input average is swap/2, nonnegative against every
positive product effect. The bound survives shared randomness.

Copying the sharp input address before preparation leaves
the sharp trials intact and saturates that bound. Drawing the
delays independently also gives equality within 10⁻⁹. Retaining
a common delay matters even though each separate launch has
the same age distribution.

All reported rate comparisons allow 10⁻⁹ absolute error per
simulated probability. A finite sample needs its own uncertainty.
The two transmitted directions have distinct prices and different
spatial charge reports. They do not establish two spin states of
one mass. This is a controlled localized preparation followed by
free propagation, with a calibrated receiver. The [electron
assignment](../../../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L699)
still needs signed spin and exchange on the same mass shell.
