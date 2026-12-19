# A native round trip seen by observer 0

**Observer 0 sends a double on its write 37 and sees it back at
its next contact with 64 after the reply, on 41.** On L3-1573002,
home 67 takes the double on 38, keeps it throughout 39 and sends
it back on 40. These readings come from an ordinary Thread
settlement. No one selected the offers, route or waits in the run.
The decoder selects a particular type of exchange afterwards.

[Plan](PLAN.md) · [Matched example](example.json) · [All counts](results.json)
· [Contact words and offers](view/hashes.json) · [Reader](read.py)
· [Independent backward check](test_ranging.py)

[What the turnaround measures](RELAY.md) · [Independent link checks](CALIBRATE.md)
· [Different waits at the same crossing](DURATION.md)

## 2a · What 0 actually reads

A challenge here means sending a signed deviation from the single
load. A reply means that an uninterrupted deviation transfers back
towards the sender. These are naturally occurring events. No home
has an addressable query protocol in this experiment. No measurement
of a retained hand at 67 or deliberate choice to answer is required.

| Origin write | What 0 sees in its comparison with 64 | What 67 sees in its comparison with 64 |
|---|---|---|
| 37 | 0 passes the double to 64 | 64 shows a double and keeps it |
| 38 | 64 still shows a double and keeps it | 67 takes the double |
| 39 | Two singles | 67 keeps the double |
| 40 | Two singles | 67 passes the double to 64 |
| 41 | 64 shows a double and keeps it | 67 takes the double again |

On 40, 64 compares with 0 **before** receiving from 67. On 41
it compares with 0 **before** passing the double back to 67.
The word at 0 on 41 is 50. Its four ternary digits give the
two before and two after loads in local order, $(1,2,1,2)$.
Thus 0 sees the return even though it does not take the double.
The earlier sighting at 38 would be a false turnaround.
Matching requires the other reports in the delivered history.
[All four receivers](example.py) agree on the active reports.
0 and 64 seal at 123, 67 at 122 and 1279 at 119. Count one history.

Across the three late windows 0 itself had 12, 5 and 3 candidate
launches respectively. Only this one reached the selected return
comparison. The short history 1573002 had an inconclusive
[electrical cost difference](../compass/LATE.md).

## 1 · What can make the round trip?

At each close $t$ from 22 through the penultimate close, take every
home A carrying a vacancy or double. Call its deviation $q=-1$ or
$+1$. Require a transfer to M on $d=t+1$, then a transfer to a
nonadjacent B on $r=d$ or $d+1$. Continue only while the deviation
is uniquely traceable. Cancelled paths and encounters with the
same deviation end the trace.

B must retain it through the next complete write. Inspect B's
contact with M on $s=r+2$. Require B to have kept it up to this
contact and M to enter single. Accept either ordering of the two
offers. Look for the next contact of M with A in M's actual slot
order. A reads M's incoming load there, on $u=s$ or $s+1$.
Trace the intervening M contacts separately. A local match can
come from another transfer.

| L3 start | Candidate launches | Depart | B takes | Full hold | Eligible reply | B sends | Traced displays at A | A takes |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1573001 | 7,166 | 6,186 | 4,655 | 337 | 205 | 105 | 73 | 40 |
| 1573002 | 2,570 | 2,067 | 1,518 | 103 | 65 | 36 | 24 | 7 |
| 1573003 | 7,728 | 6,633 | 5,013 | 354 | 231 | 115 | 87 | 51 |

Of 501 opportunities, one transmission runs out of active records
before the next M–A contact. Among the other 500, A sees a matching
load 190 times. **Six are unmatched** by a continuous return. On
five, B did not even send. On one, the path broke after emission.
No opposite deviation was seen in the selected slot. The preceding
A–M slot also had zero matches. These counts include overlapping
trips. [The full breakdown](results.json) includes like encounters,
nontransmissions, departures on other routes and windows ending at
consent. A backward walk from B's measured offers independently
recovers the same 501 opportunities and display outcomes.

### Does A see a signal beyond the appointment order?

When M sees B immediately before A on the same write, there is
a finite implication. On input $(1+q,1)$ at B and M, let $F=1$
if M wins for $q=1$ or loses for $q=-1$, and $F=0$ otherwise.
The split gives M the load $1+qF$. There is no intervening slot at
M. A's own next comparison word therefore shows the deviation $qF$
before any split there. The same implication holds going out.
For the descriptive outward control use the first slot at A with
M single and B immediately next at M outside A's neighbourhood.
B sees the deviation on all 7,568 transmissions and a single
on all 7,366 nontransmissions. B takes it on 3,692 transmissions.

For the [planned](PLAN.md) return test choose at most one such
immediate opportunity per write before using that write's offers.
Use the least $(A,M,B,t)$ among completed holds with the specified
order. Skip it if B moved, met another deviation or M was busy before
the contact. Never move on to another candidate that write. These
eligibility conditions depend only on the past and slots preceding
B–M. No future appointment, receipt, sign or quartile enters.

| L3 start | Chosen | Eligible | B sends | Correct binary readings at A | Correct one slot of A–M earlier |
|---|---:|---:|---:|---:|---:|
| 1573001 | 83 | 67 | 36 | 67 | 31 |
| 1573002 | 24 | 17 | 11 | 17 | 6 |
| 1573003 | 96 | 78 | 43 | 78 | 35 |

Under a fair fresh offer direction and a conditional null that A's
binary display carries no information about it given the pre-contact
history and order, each trial has success probability one half.
Bet twice the current score on a match, zero on a miss and retain
the score when skipped. Starting at one, the conditional mean stays
one. The chance of ever reaching 100 is at most 0.01 per history by
the nonnegative martingale bound. Scores were $2^{67}$, $2^{17}$
and $2^{78}$. The calibration assumes ideal independent offer draws.
It excludes conditioning on future bookings, realized stopping time
or hashes committing the answer. These histories had earlier uses.
The structural implication is the stronger check. The effect is
already predicted by the split rule.

## 2b · Which waits and ranges are known?

Each origin advances by $\pi/(6\log 3)$ per active write. Compare
$u-d$ at A to $s-r$ at B. The latter is two labels by selection.
B's two actual readings and intervening stationary write establish
occupancy, with no assigned elapsed time within either endpoint write.
At equal reference rates the difference of differences is
$(r-d)+(u-s)$ in label units. The two terms on the right are
protocol alignments across homes.

| Labels after subtracting B's interval | 0 | 1 | 2 |
|---|---:|---:|---:|
| Traced displays | 103 | 74 | 7 |

If an event can occur anywhere in its write, each local interval
has up to one write of endpoint uncertainty. Even the two-label
case at 0 has no strictly positive lower bound after allowing
both uncertainties. Waiting at M also enters the comparison.
Neither a signal speed nor a physical radius follows.

The original groups show why a timing comparison needs controls.
These are **traced displays / eligible offers / candidate launches**
at the frozen start labels. The groups were chosen using the whole
load history. These are descriptive counts only.

| L3 start | Low electrical group | High electrical group |
|---|---:|---:|
| 1573001 | 39 / 97 / 3,786 | 8 / 27 / 1,002 |
| 1573002 | 2 / 18 / 702 | 9 / 16 / 626 |
| 1573003 | 64 / 162 / 5,468 | 8 / 30 / 692 |

**Electrical control.** Given the closing loads, the measured electric
closes and fixed ballot recover every next local order on these
2,031 transitions ([priority check](../compass/priority.json)).
In that order, each contact splits its known incoming loads by the
measured offer direction. [Both digit copies](packet.py) agree with
this recurrence at every contact. By induction from close 22 these
electrical inputs account for every load display above. They do
not predict the electrical inputs themselves. This leaves a native
electrical explanation for all the observed timings. An independent
gravitational response, an optical distance and persistence of a
particle remain open.

## Replay from the repository root

[Original manifest](../compass/view/manifest.json) SHA-256
`f5c13bd46eb49de4e24a8148ef5fea0c769d9d3b5db913cddaeaff6cc30b7864`.
The [compact records](view/hashes.json) contain paired digit words,
appointment lists and packed lower-address wins from complete
deliveries at 0 and 1279. These are copies of the same measurements.
The full [settlement instructions](../compass/REPLAY.md) reproduce
the original files, delivery audits and legal-order checks.

~~~sh
p=model.candidate_laws.unison_thread.ranging
d=model/candidate_laws/unison_thread/ranging
python -m "$p.read" | cmp - "$d/results.json"
python -m "$p.read" L3-1573002  # every candidate, including misses
python -m pytest -q "$d"

# With the full original archive
full=../runs/thread-compass-157
work=$(mktemp -d)
python -m "$p.packet" "$full" "$work/view"
diff -qr "$work/view" "$d/view"
python -m "$p.example" "$full" | cmp - "$d/example.json"
~~~
