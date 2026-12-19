# A field response back at the sender

**Home 299 can read a distant choice in its own measurements.**
On L2-8093 its three opening comparisons give 001. At home 218
the field reports up to write 15 favour 001 over seven other
possibilities. Home 218 makes a fresh decision at 16. By write
44 the reports at 299 favour the correct combination of three
distant decisions, including this one.

**The outgoing signal matters to the return prediction.**
Remove the part of the central impulse at 218 that distinguishes
the launch from its opposite. The remaining prediction loses
6.63 natural log units at 299. This comparison uses the
calibrated interaction. The noisy impulse reading at 218 by
itself does not resolve the removed part.

A relay here is a site where the incoming field interacts with
a fresh setting. The choice is random. Nobody is programmed to
copy a received word. The [clock and distance test](RELAY_GEOMETRY.md)
explains why the return gives no measured speed of light.

[Recorded settlements](manifest.json) · [Choice and scoring](round_trip.py)
· [All words and results](round_trip.json) · [Remote phase calculation](relay_turn.py)
· [Phase controls](relay_turn.json) · [Impulse calculation](relay_echo.py)
· [Return results](relay_echo.json) · [Replay](README.md#replay)
· [Choice checks](test_round_trip.py) · [Independent force calculation](test_relay_turn.py)

## 1 · Which observer histories enter?

Take the [eight settled Spindle spheres](README.md) unchanged.
Verify delivery to 0 and 79 on the smaller spheres or 0 and 319
on the larger ones. Each observer can compare the settings and
transactions once the journals have arrived. The detector answers
come from the named origins during repair. A report copied to
several homes counts once. The comparison uses neither delivery
delays nor digests to predict field values.

**The outgoing word.** At a home with three even incoming totals
on its first appointments, conceal the signs of the three opening
differences. Retain their magnitudes. A bit is one for a positive
lower-address minus upper-address reading. Even totals split
identically on either sign. Under the supplied Gaussian comparison
law the three signs are independent and fair. They change the
port turns driving the field.

**The reply word.** At three distant contacts use the
[compensating comparisons](../unison_loom/LATE_SIGNAL.md).
An odd total at write $k$ can send the extra unit either way.
For the retained choices a reversal changes no other transfer.
The next comparison on that contact compensates at $k+1$.
Both alternatives give the same subsequent loads and stopping
decisions. When hiding a reply, remove its contributions to
both gains. Give the predictor no original load tuples or
hand answers. The speaker and listener names are addresses in
this comparison.

**Selection before scoring.** Use eligible pairs at writes 8 to
22. The two loops incident to each distant contact must be
distinct from the other four. The observer with the smaller
address on that contact has both loop reports. Count corner
edges from the sender's three loop addresses. Require a shortest
distance $d_j$ of at least two to each of the three pairs.
For contact angle magnitudes $z_i$ in units of $\sqrt{12}$
of the raw difference, maximize

$$
\prod_i|\sin z_i|\prod_j
\left(\frac{\min(k_j-1,44-k_j-1)}{d_j}\right)^2 .
$$

The first factor favours distinct opposite turns. The second
leaves room for both directions. The four smaller spheres have
fewer than three eligible pairs each. On the larger histories
there are 8,470, 3,007, 5,280 and 367 possible selections.

The rule is invariant under the six hidden choices. Reversing
the first three never changes a transfer. Each later choice
preserves its eligibility. The disjoint comparisons within a
block rejoin before a later block starts. The tests run all 64
combinations on each selected history under both legal service
orders and check the gains and consent flags at every write
through 44. No alternative detector reading is counted as data.

## 2a · What do the local meters say?

Use the [conditional predictor](../unison_loom/READER.md).
Its field inputs are the three port addresses per home, the
candidate opening contrasts and the transfer ledger under that
choice. All answers have independent Gaussian errors of variance
3 given the settings and words. This assumption uses zero
feedback from these errors. The opening differences cancel
the common electric mean. Compare the two directions separately,
revealing the opposite word in each test.

* Outward, use just the two incident loops at each relay through
  its own $k-1$. The relay measurements precede the decision.
* Inward, use just the originating home's three loops and
  three closing electric reports through its write 44.

| History | Sender | Relay homes at local decision writes | Sent | Outward prediction | Reply | Inward prediction |
|---|---:|---|---|---|---|---|
| L2-6093 | 317 | 26 at 16, 230 at 18, 38 at 22 | 000 | 000 | 011 | 011 |
| L2-7093 | 37 | 153 at 12, 65 at 18, 314 at 20 | 101 | 101 | 101 | 111 |
| L2-8093 | 299 | 218 at 16, 314 at 22, 128 at 22 | 001 | 001 | 010 | 010 |
| L2-9093 | 288 | 149 at 8, 80 at 12, 229 at 14 | 100 | 110 | 110 | 110 |

For instance, 299 records differences −8.491, −2.427 and 4.616
on contacts 352, 354 and 357. On contact 369 the measured
difference at 16 is −2.842. Home 218 loses one unit and then
has zero gain on the next visit. The alternative would give
zero and then −1. At 44 the three closing reports at 299 are
−0.576, −2.411 and 3.666. The full series enters the score.

Sum the negative squared errors divided by six. If there is no
information about a hidden word given the retained settings,
the word is uniform even given the answers. Rank the actual
total score among all $8^4$ assignments, counting ties against
it. These are four previously examined histories.

| Panel | Detector components | Sum of squared errors divided by 3 | Assignments at least as good |
|---|---:|---:|---:|
| Outward through the preceding write | 1,504 | 1,481.88 | 3 of 4,096 |
| Outward at the first marked loop reading alone | 96 | 75.85 | 23 of 4,096 |
| Inward through 24 | 1,440 | 1,463.98 | 1,768 of 4,096 |
| Inward through 32 | 1,920 | 1,947.01 | 109 of 4,096 |
| Inward through 44 | 2,640 | 2,706.45 | 3 of 4,096 |

These ranks test conditional independence on the specified
panels. The comparisons overlap. They cannot be multiplied,
and success in both directions pooled across sites does not
establish a particular reflected pulse. The following test
uses the actual interaction to isolate a path back.

## How can the fresh choice reach the sender?

Let $Y=i\,\mathrm{diag}(1/3,1/3,1/3,-1/2,-1/2)$,
$h=1/3$ and $s=c-1/2$ for one reply bit $c$. Relative to
the midpoint of the two possible drives, the electric increments
on its edge are $sY$ at $k$ and $-sY$ at $k+1$.
Subtract the first offset from the electric variable between
those updates. From $k+1$ onward factor $\exp(hsY)$ out of
that link. This commutes with every allowed link and drift.
The compensating gain removes the electric offset exactly.
The midpoint is an algebraic reference used by the reader.

In the resulting equations the only explicit appearance of
the bit outside its own contact is at **two loops**. From
$k+1$ onward a traversal with orientation $C_{eg}$ gains
the central factor $\exp(C_{eg}hsY)$. The same factor appears
in the cyclic product used to differentiate the loop.
A closing report on the original contact at $k$ would also need
the half-step offset. No such report enters the return test.
Holding the initial settings and remaining gains fixed, any
effect of the reply on the sender's loop and electric readings
must pass through these loop forces. Hand signs have other paths
and are excluded from that statement.

The direct link update and the independent calculation using
the two loop phases agree to within $1.6\times10^{-9}$ on the
selected histories. With the loop force suppressed, the remote
predictions coincide for the opposite settings in both controls.
Delaying all three phases by one write costs 23.79 natural log
units at the senders. The result is conditional on the calibrated
drive and propagation law.

## Which part of the incoming response comes back?

Use the first marked loops, at $k+1$. In detector orientation
let $A,D$ be their complex triplet and doublet traces. The
central response is

$$
z=(2\Im A-3\Im D)/5,\qquad
\Delta E_{\rm central}=-hBz,\qquad B_{eg}=6C_{eg}/\deg(g).
$$

The observed version of $z$ has error variance $39/25$.
For the launch and its bitwise complement, keep the same
reply decisions. Run both predictions. At each selected relay
replace its central $z$ on both paths by their average at that
write. This removes the difference attributable to the launch
in that part of the relay response. Preserve every other force
component and propagate subsequent changes. This intervention
on the predictor preserves the measured transfer divergence
because each column of $B$ is a circulation. It is a controlled
comparison of the decoder, with no second observed settlement.

Apply the change at all three relays in each history. Compare
the resulting sender forecasts to the same recorded answers.

| Changed prediction | Observed gain for the ordinary response | Expected gain under the calibration |
|---|---:|---:|
| Remove the launch difference | 53.13 | 54.11 |
| Exchange it for the opposite launch | 76.00 | 68.31 |
| Remove it, then restore the missing impulse one write late | 20.80 | 17.71 |
| Remove only the component odd in both launch and reply | 1.53 | 1.19 |

The last comparison takes half the difference of the two
opposite phase responses at fixed incoming links before
averaging across launches. It is inconclusive. The evidence
supports a return sensitive to the incoming wave under the
specified dynamics. It does not require a separately detectable
nonlinear product of the two messages.

For the first comparison let $\mu_0$ be the altered sender
prediction and $\mu_1$ the ordinary one. In the linear family
$\mu_0+b(\mu_1-\mu_0)$ the recorded sender reports give
$b=0.991\pm0.096$ with one standard error. Restricting the
change to 218 alone gives the opening example. That example
was picked after comparing the sites. The gains for changing
one relay at a time cannot be added.

**What the impulse meters alone establish.** At the 24 relay
loops project the measured $z$ about the two-launch midpoint
onto the predicted half-difference. The coefficient is
$0.364\pm0.994$. Even using all four loop components gives
$0.738\pm0.617$ for this particular contrast. These agree with
one and also permit zero. The eight-way rank test uses a
different comparison. The stronger return result requires
the calibrated propagation model. Data at the relay alone
do not identify each impulse exactly.

The next issue is whether this response supplies a light travel
time on the sender's own clock. [The clock and geometry
checks](RELAY_GEOMETRY.md) separate that question from detecting
the return.
