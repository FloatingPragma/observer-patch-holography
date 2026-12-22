# Does the clock keep running during final delivery?

**Home 42 on L2-8093 can rule out an ideal stopped hand.**
It reset on write 66, received the last active records and
read minus on write 88. With no intervening rotation its
analyser must read plus. With Loom's 22 increments, minus
has probability one quarter.

**How much of a clock interval measures distance?** Under
one common clock calibration the final signs give a lower
limit on the time per extra delivery step. A five-contact
[reply to observer 0](SEAL_RANGE.md) gives a smaller upper
limit on a uniform flight time. In that comparison over
half the step must be spent on something besides flight.
[Letting distances grow](SEAL_RANGE.md#could-expansion-explain-the-difference)
still leaves a discrepancy under a shared calibration.
Waiting at a relay makes several descriptions possible.

[Investigation order](SEAL_PLAN.md) · [Clock reader](seal_clock.py)
· [1,600 local records and forecasts](seal_clock.json)
· [Interval calculation](seal_profile.py) · [Numerical results](seal_profile.json)
· [Independent checks](test_seal_clock.py) · [Conditional implications](SealClock.lean)

## Replay a local measurement

From the repository root with the model dependencies installed run

~~~sh
python -B -m model.candidate_laws.unison_loom.seal_view loom-seal.html
~~~

Open the file locally. The [replay](seal_view.py) starts at home
42. Change the number of clock increments and compare the
probability of the fixed outcome with the [other receivers](seal_template.html).
The echo panel gives predictions for a further experiment.
To repeat the calculations, run the same command with the last
module name replaced by each of `seal_clock`, `seal_profile`,
`seal_trip` and `seal_wait` and omit the file argument.

## 1 · Records and 2b · Agreement

Use the [same complete settlements](manifest.json) from random
initialization on 80 and 320 homes.
[Download the archive](https://floatingpragma.ai/experiments/lss202-data.html#data-loom).
Manifest SHA-256
`e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902`.
The reader checks file hashes and the two receipts at homes 0
and 79 or 319. They agree on the active commitments.

At the end of T active writes each home begins with its own
final prefix. It imports all new origins held by its partners
on the preceding delivery write. Induction gives first arrival
at graph distance d. The first write with no new origins is
$D=1+\max d$. The receiver then seals. Verify its final sign,
arrivals, active digest and local root with the [version
check](../../archived_laws/unison/versions.py). Changing its sign breaks the
commitment. The tests also flood the packets separately at
each receiver and compare the arrivals.

**Only the receiver has its own terminal sign.** The shared
active commitment ends before those final signs. The pooled
statistics compare the owners' separate files outside the
simulation. A home can make the individual prediction from
its own records. No claim here gives home 0 the other 319
terminal signs.

## 2a · What does the hand predict?

On an active write a change at any of the three appointments
triggers a read and reset at the end of the write. Use the
last such reset or opening preparation. In the $a$ subsequent
active writes there is no load change at that home. Hence
there is no hand exchange there. All earlier transport drops
out. The [interaction](law.py) now requires just three
ordered port turns per write. Each angle is the measured
opening difference divided by $\sqrt{12}$ with the local sign
of the contact. The [terminal operation](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_weave/law.py)
adds only central phase until the read.

Starting with the reset components 0 and 3 equal to
$1/\sqrt{2}$, apply these port operations without the central
phase, which commutes with them. Call component 0 x and
component 3 y. Multiply y by $-i$ on odd homes. The probability
of plus for a total phase u is

$$
p(u)=A+\Re(C e^{-iu}),\qquad
A=(|x|^2+|y|^2)/2,\qquad C=\bar x y .
$$

The fixed forecast is $u=(a+D)\pi/6$. A second forecast uses
[the L1 active fit](CLOCK_FIT.md) of 0.525344 radians per
increment. These predictions use the prescribed reset, port
calibration and analyser. They require no seed or evolved
link. An independent check uses only the local packet,
diagonalizes each port generator and advances the central
phase on every period. Across all 1,600 owners the probabilities
agree within $10^{-10}$ at the L1 rate.

| L2 history | T | Plus out of 320 | Plus expected | Final reset and forbidden minus | Gain over missing last increment |
|---|---:|---:|---:|---|---:|
| 6093 | 165 | 70 | 74.91 | None | 43.04 |
| 7093 | 87 | 89 | 71.96 | Home 204 | 9.62 |
| 8093 | 66 | 87 | 83.07 | Home 42 | 11.42 |
| 9093 | 44 | 96 | 96.50 | Home 2 | 48.41 |

Each named home has $a=0$, even parity and $D=22$, giving
$p=(1+\cos u)/2$. The zero is exact in the ideal mathematical
analyser. With an illustrative one percent independent sign
error in both models, the forecast gains 76.77 log units on
L2 over a stopped delivery hand. With ideal detectors the gain
over skipping the final increment is 112.49. The L1 rate
outperforms the nominal rate by 0.33. These are relative
scores, with no absolute goodness of fit implied. In
particular 7093 records about 2.6 conditional standard
deviations more plus signs than forecast.

For a count check, convolve the individual Bernoulli laws
given the measured settings. The absolute deviation in 7093
has tail probability 0.00919 considered alone. Across all
eight independent preparations, the probability of a maximum
absolute standardized count discrepancy at least this large
is 0.06982. This exploratory comparison was added after
seeing the counts. The tests check the calculation separately
by Fourier inversion. Retain 7093 in every L2 comparison.

Every L1 home has $D=12$, a whole turn. Likewise 60 homes per
L2 case have $D=24$. In those groups zero and full delivery
are indistinguishable at the nominal setting. Keep those
owners. The other L2 groups have 200 homes at 22 and 60 at 23.

## How much phase per additional delivery write?

Allow an unknown active turn $\alpha$, an independent common
final phase $\phi_s$ within each settlement s and a common
slope $\beta$. Use

$$
u_i=a_i\alpha + \phi_s +(D_i-23)\beta .
$$

An arbitrary common wait, close operation or time of starting
the delivery can enter the offset. A missing last increment
is then indistinguishable from an offset change. With active
turn fixed at $\pi/6$, even the best common duration per
settlement loses at least 16.65 log units. Now free the active
rate as well.

| L2 panel | Active turn in radians | Extra step in radians | Lower limit on step / active period |
|---|---:|---:|---:|
| All 1,280 | 0.51733–0.53076 | 0.21475–0.75472 | 0.4080 |
| Exclude 66 resets on last write | 0.51637–0.53095 | 0.20248–0.79154 | 0.3859 |

These are outer bounds. The ratio uses joint cells. It assumes
a common constant proper frequency across both phases of the
experiment and no additional winding of the active turn.
The [modular interpretation](MODULAR_CLOCK.md) divides the
phase by $\log 3$ for the specified reference algebra. Neither
operation gives SI time or identifies the optical clock of a
bulk field. Extra windings of the active phase, a change of
frequency, or independent offsets by delivery count can remove
the time bound. The measurement compares different homes at
different counts. No individual home reads the duration of
a single hop.

## How the numerical bounds work

Condition on the active records. Under the model the final
signs are independent draws. For any proposed product law P
and the fixed nominal forecast Q, the P expectation of Q/P
is at most one, summing over outcomes of positive P probability.
Exclude a parameter when the log gain of Q exceeds $\log 20$.
For this fixed family and comparison, the probability of
excluding the true point is at most five percent. This gives
a simultaneous set for the parameters of that model. The
investigation is exploratory. There is no adjustment across
different experiments or families selected after inspecting
these records.

Bound the likelihood throughout each cell. Write p for the
observed outcome probability at the centre, with derivative
p' in angle. For a phase displacement h bounded by r,
put $P_0=p+|C|r^2/2+\epsilon$. Taylor's inequality and the
log tangent give

$$
\log p(u+h)\le\log P_0+p'h/P_0 .
$$

Sum the linear terms before maximizing over shared shifts.
First use 2,048 active cells and 32 phase cells. Centre ages
within each count and permit independent phases by count and
settlement. Subdivide each surviving active cell 16 ways.
Use 512 cells each for slope and offset with periodic wrap.
Maximize over each settlement's offset. On the full panel
the coarse exclusions have log gain at least 9.498. On the
remaining cells the lower gain is 15.210 for zero slope and
7.984 for a ratio at most one fifth. The calculation uses
floating point with $\epsilon=2\times10^{-10}$ per reading.
[Lean](SealClock.lean) checks the log tangent and timing
implications. The floating point bounds and physical premises
are separate checks.
