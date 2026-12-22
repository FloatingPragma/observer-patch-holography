# Can fixed detector delays explain the lag?

**Fixed delays at the two senders and two receivers cannot reconcile
these timings.** Homes 1 and 12 each see a fast local response to
an electric pulse and a later response from the other home. An
actual request and reply can change the electric closes on those
same two receiving contacts within two periods at 1.

The exclusion requires the same physical stations and travel law
across preparations. The electric pulses admit a separate description
with a wait at every stage of transmission. That description reproduces
the measured waveforms at different physical ranges.

[Reader](square.py) · [All measurements](square.json) ·
[Finite implications](Square.lean) · [Checks](test_square.py)

## 1 · Which records enter?

This is a retrospective analysis of [Relay](../../law.py) on
complete L0 spheres. The [electric sweep](../../exchange/BEARING_PLAN.md)
comes from 304 settled histories. We use the 48 matched calibration
runs, with opposite unit currents on 24 source contacts, initial
full turns and no further transfers through write 25. The reader
checks the archive and all 6,080 seals. The [request and
reply](../../local_reply/README.md) uses local switches instead,
with ordinary offers between the endpoints. Both acquisitions
checked opposite service orders and delivery to all twenty homes.
The reference interval is $\pi/(6\ln 3)$ at each active origin.
The two sides can compare after consent. We keep the origin write
of every reading.

## 2a · Compare the same two local electric meters

Use the half-difference of the positive and negative electric closes.
The table enters the lag from the first close and the shift at that lag.
Thresholds $10^{-10}$, $10^{-8}$ and $10^{-6}$ give the same first
response bins. The four records are sweeps 2, 3, 14 and 15. All four
comparisons use matched meter errors. A single noisy reading need
not reveal such a shift.

| Launch | 11 at home 12, contact 17–12 | 5 at home 1, contact 5–1 |
|---|---:|---:|
| 1 at home 1, contact 1–0 | 3, −0.00472337 | 1, −0.13285381 |
| 9 at home 12, contact 12–11 | 1, −0.13285381 | 3, −0.00472337 |

Here is the check on the other preparation.

* On fixed ballot 38, during write 2 only the sender's opening
  error on 1–0 changes. The vacancy travels from 1 through 0, 4,
  7 and 17 to 12. The electric close on 11 shifts by −1. Home 12
  records (28,10,10) instead of (40,40,40).
* The [feedback](../../local_reply/JOURNAL.md) reads the last
  committed word at 12. Enabling its reply changes only its opening
  error on 12–11 on write 3. Compare all 192 pairs from this prefix,
  each settled from its opening. In fifteen the electric close on 5
  shifts by −1 and 1 records code 28 on that contact. Fourteen have
  (40,28,10) at 1. In repeat 179 the last code is 22. The vacancy
  has met a double. The earlier arrival is readable even when the
  vacancy does not survive the final slot.
* None of the 128 pairs on the other two received prefixes gives
  this shift on 5. Four fixed-11 enabled trials fail to pass the
  vacancy to 11 at the switch. The reader retains all of them.

Every change in the electric close on the switch write, over all
30 contacts, agrees with the change in local transfer to $10^{-10}$.
The ring readings agree exactly between those arms on that write.
The [electric kick](../../../unison_loom/connection.py) adds the
local gain to the previous field and the force computed before
this drift. This explains an immediate response to arrival by
transfer. On the electric sweep the same receiving contacts have
zero gain after launch. The two preparations measure different
routes into one meter.

## 2b · Eliminate the four endpoint delays

Let $a,b,c,d$ be the nonnegative minimum travel times in row order
in the table. They can be asymmetric. Give each transmitter an
arbitrary shift $x,y$ and each receiver an arbitrary shift $u,v$.
These can include clock offsets or launch advances. Require each
shift to transfer across the entries in its row or column. Allow
additional terms $p,q,r,s$ depending on both endpoints together.

Assume an equal period at the stations and first response in the
bin $(k-1,k]$ containing the shifted arrival. The remote and local
bins then imply

$$
 2<a+x+u+p,\quad 2<d+y+v+s,\quad
 b+x+v+q\le1,\quad c+y+u+r\le1.
$$

Subtracting cancels all four shifts. Write $J=p+s-q-r$. Then

$$
 2<a+d-b-c+J.
$$

If 1 launches after its first close, 12 responds on receipt, and
the third close at 1 includes the reply, the available duration is
at most two wall periods under the calibration. Require the same
contact locations and the same minimum travel times $a,d$ for these
two legs. With any nonnegative intervening wait $w$ this gives
$a+w+d\le2$. Consequently

$$
 J>b+c+w\ge0 .
$$

**This excludes every additive endpoint explanation** under these
conditions. The argument uses no angular chart, reciprocity,
triangle inequality, gravitational field or specified dimension.
The [Lean proof](Square.lean) starts at the bin inequalities and
the conditional two-period budget. It does not assign a physical
location to an offer, transfer calibration across different
openings, or infer the bin assumption from silence. The
[late-switch test](../PLAN.md) compares a common first commitment.

### Link to the clock and gravity comparison

Two other measured tables with the same lags use sources 1, 9
and receivers 16, 2, or sources 5, 9 and receivers 12, 6.
Allow arbitrary fixed endpoint delays again.

* For a reciprocal metric the triangle inequality bounds
  $a-c$ and $d-b$ above by the distance between the two
  transmitters. Thus each transmitter pair requires distance
  greater than $1-J/2$. With $J=0$, both 1 to 9 and 9 to 5 take
  more than one period. This second contradiction localizes the
  request at the reply switch instead of its earlier arrival.
* With the [measured angles](../../exchange/DEPTH.md), midpoint
  placement and isotropic distance, the diagonal in each of
  these tables is at 144° and both local readings are at 60°.
  Thus $D(144°)-D(60°)>1-J/2$. For $J=0$ the
  [two-return bound](../../elapsed/GRAVITY.md#two-returns-to-home-0)
  of 1.060563 on the peak static rate survives all fixed endpoint
  shifts. If no clock runs faster than the wall, that comparison
  needs $J/2>0.96024159$ with the same other assumptions. This
  includes identifying the hand with proper time even through
  [neutralization](../carrier/README.md). The pulse data supply no
  such identification.

## What if the first visible signal waits along its route?

Take the signed contact by ring incidence $C$ from the delivered
records as in the [angular test](../../exchange/DEPTH.md). Two
contacts are adjacent here if they share a ring. Of 696 directed
comparisons away from the launch, 600 have a detected response.
All 600 visible lags equal the shortest number of adjacency steps.
The 96 silent pairs all have a two-step path.

For the held pulse, use the calibrated recurrence with $E_1$ the
unit transfer and $u_1=E_1/3$. After each close, send $u_k$ to
all neighbours. At the next update compute

$$
 E_{k+1}=E_k-Cg(C^\top u_k),\quad
 u_{k+1}=u_k+E_{k+1}/3,\quad
 g(v)=0.48[\sin(v/3)+\sin(v/2)] .
$$

Each contact needs only its own data and its neighbours' messages.
This predicts all 18,000 electric half-differences through write 25
to $10^{-13}$. The [three-column calculation](../../exchange/bearing.py)
gives $C^\top u_k=Bz_k$ with rows of $B$ zero or signed basis rows,
so $g(Bz)=Bg(z)$. Exactly the 96 silent cases have a zero receiving
row in $CB$, checked with integer arithmetic. This accounts for
silence while this held recurrence applies. It imposes no minimum
travel time.

**Two compatible ranges.** As an explicit timing control, put the
contacts at midpoints on the boundary of flat optical balls of radii
0.05 and 0.08 in units of one wall light period. Use aligned unit
periods and a receiver that updates at the next tick. The maximum
adjacent travel time is respectively 0.05 and 0.08. Every packet is
available by the same update in both balls, so induction on $k$
gives the same electric samples. The travel times between remote
contacts in the first table are about 0.09511 and 0.15217 respectively.
Even five trips each as long as the diameter fit in one period for
both scales, sufficient for the contact travel budgets when switches
and local operations have negligible duration. The comparison does
not fix those durations.

The [prefix implication](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/DecoderPremiseGates.lean)
therefore rules out identification of this travel time from these
sampled pulse responses alone. A [late-packet control](test_square.py)
breaks the timing condition. The two radii are illustrative choices
for this comparison. The same sample equivalence holds at radii
$10^{-5}$ and $5\times10^{-6}$, where the separate
[small-radius control](../../elapsed/GRAVITY.md) also applies to
the hand thresholds.

This is a timing ambiguity on the named measurements. It supplies
no model of the gravitational source, proper time of matter, or
particle spectrum. A discriminating experiment would have to locate
arrival independently of the next update, or constrain the intervening
waits by other records. A changed detector at one end alone does not
establish that arrivals between updates are prompt.

## Replay

From the repository root use

~~~sh
python -m model.candidate_laws.unison_relay.latency.range.square
python -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_relay/latency/range
cd Lean
lake env lean -DautoImplicit=false ../model/candidate_laws/unison_relay/latency/range/Square.lean
~~~

All measurements use the archived settlements. The geometric
timings and arithmetic controls introduce no additional trials.
