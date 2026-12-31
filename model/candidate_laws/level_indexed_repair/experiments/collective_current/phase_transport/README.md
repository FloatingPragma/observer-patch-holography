# A travelling change in the order of payments

At Level 202 register 65180, the first two groups of payers
were **02 then 12**, whichever way the disturbance approached.
The next group identified the sign. From one direction only
side 0 paid. From the other, sides 0 and 1 paid. Changing
the surrounding traffic reversed both directions of travel.
An incomplete launch also fooled the short detector.
A [comparison across the panel](LIFT.md) rejects those
partial launches and tests whether two or three changes
that meet continue to move together. A [stationary pair](PROBE.md)
in different traffic removes the first passing signal.
On [six stripes](MOVING.md) two changes meet, split and
meet again at a new reader. An intervention removes one
branch while either single launch gets through.
[Eight stripes](paired_clock/README.md) support both repeats
on one preparation. A [delayed report](paired_clock/ECHO.md)
distinguishes one arriving branch from zero or two.
[Reverse a loop](RINGS.md) and two arrivals can look
exactly like separate launches. [What the later pages
reveal](PAGES.md) tests their earlier encounter with
the same readers on two sphere levels.
[Opposite arrivals](STORAGE.md) change a persistent
local reading. Shortening the prepared region breaks
the late comparison on both levels.

One unit moved and two first doors turned at launch. Their
combined effect can travel indefinitely in a repeating
interior. There is a simpler account of this motion. One arm
has the holdings and first doors obtained by paying two
contacts early. This explains how the observers can keep
different books yet finish with identical balances.
[Which changes get through ordinary stock four?](STOCK.md)

These are measurements and calculations on [level-indexed
repair v0.1](../../../SPEC.md). The final law remains open.
[Plan](PLAN.md) · [Openings](opening_chart.py) ·
[Prediction](translation.py) · [Local readers](local.py) ·
[Contact audit](read.py) · [Native runs](acquire.py) ·
[Records](passage.json.gz)

## 2a · What the receivers can tell

Use the [prepared stripes](PLAN.md) on a regular
contact chart. At the reader label the three sides 0, 1, 2 in
the declared orientation. Read consecutive receipts between
issues as a group. Require another issue to close the group.
Ignore the order within a group. For example 02 says that
both neighbours on sides 0 and 2 paid. The station uses
neither the launching sides nor the laboratory division into
services. It knows the preparation and its own orientation.

Skip intact pairs from the start. Read the first changed pair
and, for A, the next group. A short book gets no decision.

| Preparation | Ordinary pair | Positive | Negative |
| --- | --- | --- | --- |
| A | 02, 1 | 02, 12, 0 | 02, 12, 01 |
| B | 12, 0 | 12, 01 | 1, 2 |

On the unrotated Level 202 chart, launch at 65180 in A.
The positive reading appeared at 65176, 64786 and 64788.
At the first, the sign was readable after five receipts
and a closing issue. At each further reader the changed
pair came one pair later in its book. The negative reading
appeared at 64140 and 64138. The third book lacked the
closing issue. In B, 64140 read the positive sign and
65176 the negative. Launching from either neighbour on
this line put both signs through **the very same register**
in separate trials. The corresponding central register on
the complete Level 5 sphere was 2034.

Score the first two predicted passages per launch on Level 5
and the first four on the Level 202 windows. Include both
central and displaced launches in A and B. Use only a
central launch in C. The test stops at a common laboratory
cut even if an observer needs another receipt or issue.

| Passage | Correct sign and pair number | Short | Wrong |
| --- | ---: | ---: | ---: |
| A | 84 | 60 | 0 |
| B | 120 | 24 | 0 |
| C positive, using the A rule | 24 | 12 | 0 |

All 48 central passages were readable. None of 180 blank
books at the five central positions gave a sign. With
the negative opening in C the disturbance stayed nearby.
At 64153 the first two groups became 01 and 012. Neither
of the next two readers on opposite sides gave a sign.

**A failed control.** In A change just the stocks or just
the first doors. At the two readers on either side of the
launch, 36 of 96 books gave a spurious positive. In a
follow-up on the same data, ask for one more group, 1
after the positive and 02 after the negative. Of 84
readable A passages, 60 confirmed and 24 ended too soon.
Of the 36 false alarms, 30 disagreed and six ended too
soon. This extra check needs a fresh test. The counts
describe the declared openings, including rotations and
priority changes of the same experiment.

## 2b · Comparisons and meetings

Match issues and receipts on each directed contact by
ordinal. Two disjoint pairs, at chart positions (−2,2) and
(−1,2), and (2,−2) and (3,−2), exchange payments on side 0.
On Level 202 at rotation zero these are 65252 with 65163,
and 64132 with 62723. Each return follows the outward
payment in the other book and precedes the next outward
payment at the origin. Across all preparations 1,176
successive returns were separated by three local receipts.
These are real cycles on the reference readers. They do
not synchronize the line of receivers or set proper time.

Send the two signs towards the origin from one or two
positions away on each side. In the longer approach,
48 readings confirmed the individual signs before the
meeting. In all 48 meetings the central station saw a
different pair, 02 then 2 in A or 1 then 12 in B. The
calculation below gives the last changed contact group.
All 36 comparisons extending beyond it matched the ordinary
traffic thereafter within the scored window. The other
12 ended at that group. Earlier receipts remain distinct.
Cancellation here concerns payments. No release of energy
has been measured.

## 1 · Why the whole pattern moves

Start with the three [preparations](PLAN.md). Use one lane
per home according to the parity of the distance from the
centre. The other lane starts parked. On an even step the
three vectors are $(1,0),(0,1),(-1,-1)$. On an odd step
their negatives apply. This chart describes contacts only.

In the uniform interior the even senders pay one or two
according to stripe. Count the incoming contacts of the
odd senders on the two stripes. They receive two and one
respectively in A and C, one and two in B. Their payments
bring the even senders the complementary counts two and
one. The next two discharges use the remaining doors,
so every hand and every holding returns to its starting
value. Checking all 81 choices for the four first sides
gives 32 such repeats with both visits occupied. From
the even stripe, eight give opposite translations of
equal length per period, 16 have a bounded sign and eight
give other motion. The search fixed the initial stocks.

Write $F_h(k)$ for the vector counting the first $k$ sides
starting at $h$. For negative $k$, subtract the previous
$|k|$ sides. Concatenation gives
$F_h(k+l)=F_h(k)+F_{h+k}(l)$. Count transfers from zero,
beginning with the even departure. A signed marker $a_t$
is a calculation of the change in payment order.

Place one marker of sign $s$ at each of R, Y and X at
indices $-2,-1,0$ respectively, with positions from the
plan. At a sender with ordinary first side $h$ and payment
count $n$, send its marker to the next side $h+n$ for a
positive sign, or the last paid side $h+n-1$ for a
negative sign. Add incoming signs. These transfers also
give the specified first two steps from R to X. The two
opposite markers in the meeting test stay separate until
they cancel. All nonzero entries thus have size one.

At departure $t$ the shift in first side is $a_{t-2}$
and the change in spendable units is $a_t-a_{t-2}$.
This holds at launch by construction. The new count is
between zero and three. At a later visit this follows
because every sender emptied its excess on the preceding
visit and can receive at most three. By concatenation,
the change in paid sides is

$$
F_{h+n}(a_t)-F_h(a_{t-2}).
$$

At each receiver the first terms sum to $a_{t+1}$.
The second terms sum to $a_{t-1}$ since each starting
side was the ending side two transfers earlier. This
gives the claimed change in stock for the next departure,
and the new shift of the sender is $a_t$. This proves
the recurrence without adding a marker to the law.

Put $D=(1,2)$. The following three intermediate positions
and endpoint suffice for the induction. Coordinates start
at X.

| Opening | First | Second | Third | Fourth |
| --- | --- | --- | --- | --- |
| A positive | (0,1) | (−1,1) | (0,1) | D |
| A negative | (1,0) | (0,0) | (−1,−1) | −D |
| B positive | (−1,−1) | (−2,−1) | (−1,−1) | −D |
| B negative | (0,1) | (1,2) | (2,2) | D |

The last three positions reproduce R, Y, X translated by
the endpoint. The stripe is preserved. Thus the whole
change in holdings and directions repeats in translation
for as long as the interior repeats. Its net stock is
zero. C keeps the positive path. Its negative path cycles
through (1,0), (1,−1), (0,−2), (1,−1) after launch.
For opposite signs starting $j$ positions out in A or B,
$a_{4j}$ vanishes. After $4j+2$ transfers the three most
recent entries vanish and ordinary payments resume.

## Reproduction and limits

Use the [regular discs](../two_remaining/MIRROR.md)
around homes 1017 and 32590. Prepare through contact
radii 15 and 25. Save the first 10 and 16 half-services
through radii 5 and 9 respectively. A contact can influence
a reading by at most one edge per transfer. Use the complete
Level 5 sphere and two Level 202 windows of radii 28 and
32 with absorbing exits. Run to settlement and verify
the saved prefixes. Reverse independent work, check the
entire Level 5 fingerprint and compare both Level 202
prefixes. The three rotations, two priorities and both
levels give 252 openings and 504 settlements.

The 22,932 local words have no payload marks. The separate
laboratory cuts check 220,350 internal tickets including
the partial launches. For the other openings the formula
predicted all 201,498 issues and 201,786 receipts, including
contacts across the edge of the reading panel. Both settled
replays also check the terminal count identity in
[the stock experiment](STOCK.md).

Run `python read.py` and `python local.py` here for the
archive checks. Use `python acquire.py` in the native
environment for regeneration and exact comparison. The
uncompressed JSON has SHA-256
`347254fef848c8679b410d5cbda824c1f49909bbffbf8b0d3d91f5eb25d6829b`.

These are two local realizations of one prepared traffic
pattern. Copying regular contacts across levels predicts
the same readings wherever the contact neighbourhood
agrees. It cannot test a scale that depends on a larger
region. The sign labels a relative advance. Electric
response, spin, a rest clock and mass remain unmeasured.

On a four-stripe guide, [four observers time a returning disturbance](half_rate/README.md) from actual payments on independently witnessed clocks. Two launch payments suffice for a signal at half the local clock frequency.

A [source within two contacts](radiated_phase/README.md) sends a signed pulse past three receivers. Waiting one source payment delays both lobes at every station. Changing the background preparation from 25 to 44 contacts determines whether the third receiver detects the pulse.
