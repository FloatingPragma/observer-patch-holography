# Can an opening sign predict later readings outside every sender?

**2a · Observer measurements.** A compensating load transfer
has [very little immediate effect](RETURN.md#a-bound-for-any-background).
Change the preparation. Use a large natural contrast in the
first openings of neighbouring homes. The sign of this contrast
sets both the allocation and a port turn. Restrict to comparisons
where the allocation is insensitive to the sign. Can the two
receivers then predict a sign-dependent component of later
readings without learning any subsequent transfers?

This is the [Loom opening sign comparison](../../unison_loom/first_reply.py)
with a different source, information cut and detector. Use the
actual Unison Spindle records and the paired Loom control. The
final law has not been found.

## 1 · Substrate

Use [the same Collider and checks](DESIGN.md) on 128 new paired
Level 2 preparations, 1762093 through 1889093 in steps of 1000.
Every start counts once. Homes 0 and 319 compare the same
field. The first 64 starts of [the surface study](results.json)
informed the choice of tag and lag. On that pilot the joint
ring forecast through lag seven picked 51 of 64 signs outside
all senders and 45 of 64 at distance at least two. The pilot
does not enter the test.

For each home require an even total on each of its three
contacts at its actual first visit. Among these homes maximize
the sum of the three squared sines of the opening contrasts
$z=(\mathrm{lo}-\mathrm{hi})/(2\sqrt{3})$. Break ties by
smaller home address. Hide the sign of the first contact in
local appointment order. Supply the relative signs on the
other two contacts, all magnitudes and all other initial
contrasts. Test simultaneous sign reversal on the three
contacts. Check that the entire first load report stays
identical under both legal schedules.

## 2a · Fixed forecast

After the first report seal two predictions of the four ring
channels for lags one through seven under the two alternatives.
Use the first transfers, with zero further drive in each
prediction. Retain the actual later transfers in the executed
law. Score later rings only, through the last available target.
Skip a missing preparation or a start with no later report,
and retain a count of both. Keep short windows. Choose the
smaller squared error, resolving an exact tie as negative.

Exclude all rings incident to the four homes at the ends of the
three contacts. Make three decisions using all remaining rings,
then those at least two and at least three corner adjacencies
from any corner of the chosen home. For a fourth, early control,
compare the lag-seven forecasts at distance at least two with
the lag-one answers at the same sites. No effect is predicted
there at lag one. Require a one-sided fair-sign tail at most
0.0025 per comparison for 1% family error. A passing early
control contests attribution. Keep the alternatives tied
when the directional test misses its threshold.

**2b · Scope.** A hit concerns a natural opening difference and
later ring readings. The receivers use a settled record with
a mask. This gives no controller the ability to choose the
sign or transmit a message on demand. A physical distance,
elapsed time, depth and particle interpretation all need further
comparisons.

## Why the first sign stays fair

The two [port projectors](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py) have rank one
and orthogonal ranges. The first turn is

$$
U(z)=I+(e^{iz}-1)P+(e^{-iz}-1)Q .
$$

Thus $\lVert U(z)-U(-z)\rVert_F^2=8\sin^2 z$. The selected
home maximizes the squared change of the three turns among
eligible homes. This choice uses only the first report.
The norm is a preparation setting. The response is measured
on different rings.

Reverse all three signs at this home. At each comparison an
even sum splits equally for either sign. Induction over the
visits preserves every incoming and outgoing load, including
the other comparisons of the neighbouring homes. The eligible
set, strength order and selected address are therefore the
same. The [reader](opening.py) checks this for both service
orders. The three starting signs are independent and fair
given magnitudes before selection. Simultaneous reversal
preserves the selection and the two relative signs. Thus the
two ordered possibilities remain equally likely.

For a fixed setting of the later comparison errors the later
load winners also stay fixed. A change of electric mean shifts
both opening readings equally. Thus the duration of the active
record and the availability of each target agree for the two
signs. This fact justifies keeping short windows. Neither
duration nor any later transfers enter the two predictions.
Under a sign-independent response on the tested rings, any
choice using only those answers and the disclosed settings has
probability one half of being correct. The binomial comparisons
count independent starts. They use the ideal detector law, with
the specified seeds giving reproducible samples.

## What must remain unchanged?

Only the three incident links can differ before the first
update. The loops containing them are at the three corners
of the selected home. Each update can add at most one corner
adjacency, by the [local force argument](MIRROR.md#what-is-too-early).
The corner at distance two cannot see a change at lag one.
The [control](test_opening.py) also checks a calculation with
the loop force removed. In that case the same drive on every
link keeps the two electric histories equal everywhere. The
initial difference stays on the three links. Every outside
ring remains identical. The force removal is a calculation
on a modified equation. All measured answers come from the
unaltered Collider.

## How much information must cross the selected contacts?

For each preparation fix the disclosed settings and availability.
Call the conditional distributions of the tested ring readings
under the two signs $P_+$ and $P_-$. For the decision region $D$
where the forecast picks positive, its probability of being
correct is

$$
p=\tfrac12+\tfrac12\big(P_+(D)-P_-(D)\big).
$$

Thus $2p-1$ is a lower bound on the total variation distance
between the two conditional distributions. It applies even to
a forecast with a poor amplitude or missing subsequent drive.
For $k$ hits on $n$ independent starts, a one-sided Hoeffding
bound gives

$$
\overline{\mathrm{TV}}\ \ge\
\max\left(0,\,2k/n-1-\sqrt{2\log(400)/n}\right)
$$

at simultaneous 99% coverage across the four comparisons.
Set the bound to zero for no observations. The bound concerns
the mean over these settings. It allows arbitrary variation
between starts. This effect size supplements the frozen sign
tests. Its coverage statement is separate.

## 2b · What could the two receivers tell?

**Homes 0 and 319 distinguished the hidden orientation on 109
of 128 starts outside every sender.** They also succeeded
using only rings at least two steps away. All 128 preparations
had an eligible home and seven later reports. No decision tied.
The [saved choices](opening.json) give one vote per start and
comparison. The two deliveries count once.

| Rings and reports | Correct | One-sided tail | Lower bound on mean total variation |
|---|---:|---:|---:|
| Outside every sender, lags 1–7 | 109 | 7.78 × 10⁻¹⁷ | 0.397 |
| At least two steps, lags 1–7 | 87 | 2.94 × 10⁻⁵ | 0.053 |
| At least three steps, lags 1–7 | 69 | 0.213 | 0 |
| Early control at two or more steps | 77 | 0.0134 | 0 |

For example, on L2-1762093 the selected home was 89. Contacts
109, 377 and 112 formed the comparison. All four decisions
favoured positive. The first contact had a positive contrast.
Even the early control can guess a particular start correctly.

### Did the early control see the source?

The early count is high but misses the fixed cutoff of 0.0025.
The [independent replay](test_opening.py) recomputes both
first responses by loop products and the two final forecasts
by Taylor steps. All 128 early decisions agree when comparing
the full squared errors. At lag one both orientations predict
identical values in all four channels at all 19,220 tested
rings across starts. In the signed channel
$(2Y_1-3Y_3)/5$ with zero-based indices, the residual agrees
with the [detector errors](audit_offset.py) within $10^{-10}$
at each ring. Only this audit uses the error stream.

In a retrospective comparison on the same starts, the seven
reports at two or more steps won alone 32 times and the early
control won alone 22 times. The one-sided fair tail on those
54 discordant decisions is 0.110 under exchangeable wins.
These data do not establish an accuracy difference between
the two tests. They give no arrival time.

### Does the result recur in earlier records?

Apply the identical choices to the earlier clock panels
separately. These records were already available. Keep them
out of the prospective counts.

| Panel | Starts | Outside | Two or more | Three or more | Early |
|---|---:|---:|---:|---:|---:|
| [Local turns](../registration/local_turn.json) | 288 | 241 | 197 | 169 | 144 |
| [Returns](../reunion_clocks/repeat.json) | 288 | 234 | 201 | 151 | 135 |

Neither panel lost a start or had a tie. The second includes
two short windows. Both support the first two comparisons.
The three-step result varies across panels and remains
unresolved in the fresh test. The high early count did
not recur.

The [Universes comparison](https://github.com/muellerberndt/universes/blob/7d4ac8568ac2677d8824c94ba1cc34ea782c977b/REACH.md)
also keeps the charge history fixed. It pools many signed
comparisons on separated rings at each individual write.
On four Level 5 preparations it detected a one-step signal
at write seven. Its Level 2 initial control was unresolved.
Here a single strong group of three contrasts per start and
a prediction over seven reports give a different test.
Our lag seven is active write eight. The results cannot
be combined into a speed or a trend with sphere size.
An ordinary surface coupling can produce the measured
dependence. A separate depth requires an independent test.

## Replay

The plan at `94ecb8fe5` precedes generation. Use the
[standalone Collider procedure](README.md#replay) and the
first panel there to reproduce the pilot. For the earlier
[clock panels](OFFSET.md#why-did-it-fail) add
`--earlier temp/held temp/returns` to the second Python command.

~~~sh
p=model.candidate_laws.unison_spindle.surface_memory
python -B -m "$p.opening" temp/surface-first --pilot
python -B -m "$p.opening" temp/surface-opening --generate "$LDC"
python -B -m "$p.test_opening" temp/surface-opening
python -B -m pytest -q model/candidate_laws/unison_spindle/surface_memory
~~~
