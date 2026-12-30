# A travelling shortage that can return or take a detour

Six receivers on the complete Level 6 sphere each read
the same one of three choices at register 7133. Each
needs only its own receipts and issues in a window of
at most twelve entries after a local appointment.
On a changed preparation the shortage takes a different
route. The first receiver it bypasses can tell. So can
the receiver where the two routes meet. **The final four
get identical records of who paid whom** through the test
on both routes.

At 7129, one spare unit stops the shortage. With no
spare it reaches another detector. The price is one
payable job on this apparatus.

We used [level-indexed repair v0.1](../../../../SPEC.md).
These results also follow on the **complete Level 202**
preparations below. We ran a finite part there and proved
which readings survive all outside choices. The final law,
a particle identification and a physical time unit remain
open.

[First predictions](PLAN.md) · [Changed routes](ROUTES_PLAN.md) ·
[Whole-sphere predictions](WHOLE_PLAN.md) · [Read the books](detour.py)

A [separate test with a free source](PACKING.md) reduces
the sufficient conditions to 202 surrounding first doors.
Six observers each recovered the source's actual choice
on three further complete Level 6 openings.

[Changing the reflector](LATE.md) can make three
observers agree on the wrong door even after four
groups of replies. A separate observer can then
supply the missing distinction.

In a [two-input test](JOINT.md), the loss of two
payments together gives a response that neither loss
alone produces. A change to the junction turns the
same detector into a reader of either loss. The first
locations failed on a whole sphere. Two replacements
work around collectors already present in the law.

[Which sign travels?](sign/README.md) On Level 4, observer
4918 predicts who misses the next payment. What that
neighbour reads depends on the exit. A [three-port
test](sign/FACE.md) would distinguish the weak pair
on the paper's code given a calibrated phase reader.

## 2a · What each observer reads

Start with four units per worker on both lanes, placement
one and no later grants. Number a register by twice the
physical home plus the lane. The original seed is 32001.
A receipt advances the local clock by one. An issue spends
one unit. One unit always stays.

At 7133, after full turns of three purchases, only two
jobs are affordable. Its first paid door determines which
neighbour it leaves out. The original skips 7108. Change
just the opening direction to skip 7122 or 7134. No
funding changes. In all three cases both purchases are
ordinary payments.

| Receiver | 7108 | 7111 | 7104 | 6945 | 2752 | 2759 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Local credit at appointment | 411 | 417 | 417 | 411 | 415 | 408 |

At that credit, finish paying all three neighbours.
The register now holds one unit. Count incoming payments
until the first issue. If there are three, finish the
three jobs they buy and count again. No clock advances
on a failure to hear from someone.

| Omitted at source | First replies | Next replies if needed | Reading |
| --- | ---: | ---: | --- |
| 7108 | 2 | | 2 |
| 7122 | 3 | 3 | 33 |
| 7134 | 3 | 2 | 32 |

The digits count replies in separate groups. The
[local reader](detour.py) gets a book and a credit.
It uses no source marks, identity of the missing payer,
other observer's book or knowledge of the chosen source
setting. The appointments and interpretation come
from the earlier calibration. The earlier directions at
each of these receivers agree under the three source
settings with either fixed order of processing incoming
payments. The first response leaves two settings tied.

### Where the second signal comes from

When 7133 skips 7134, the latter buys only two jobs.
It leaves out **7133 itself**. That is why the shortage
now goes down the original route one response later.

The following interventions compare two ways to get the
second signal. For both, give 7129 one unit at opening
and start 7106 on door 2. Change only the initial door at
7134. The arrows below trace the job each receiver cannot
buy. Paid contacts on its other sides establish the event.

```text
                 7133 → 7108
                ↗           ↘
7133 → 7134                   7111 → 7104 → 6945 → 2752 → 2759
                ↘           ↗
                 7129 → 7106
```

In the upper route 7111 lacks the payment from 7108.
In the lower route it lacks the one from 7106. The same
two purchases follow in either case. At the final four
registers even retaining every issue direction and payer
from opening through the second set of purchases leaves
the routes tied.

| Preparation when 7133 skips 7134 | 7108 | 7111 | Each final receiver | Spare left at 7129 |
| --- | ---: | ---: | ---: | ---: |
| Original | 32 | 32 | 32 | 3 |
| Turn towards 7129 | 33 | 33 | 33 | 2 |
| Turn towards 7131 | 33 | 33 | 33 | 3 |
| One spare at 7129 | 33 | 33 | 33 | 0 |
| Through 7129 and 7106 | 33 | 32 | 32 | 0 |
| Turn from 7106 to 6725 | 33 | 33 | 33 | 0 |
| Return via 7133 with the bypass available | 32 | 32 | 32 | 0 |

One spare at 7129 versus none is an isolated change
of opening stock. In both tests 7129 receives two
payments with 7134 missing. The spare lets 7129 still
buy its third job at 7106. When 7133 omits 7122 instead,
7129 gets three payments and needs no spare. Changing
the exit from 7106 sends the shortage to 6725, where
an independent book confirms it.

The other two source settings keep the original six
readings in all seven preparations. Both receiving
priorities gave these results. All 42 runs reproduced
the same selected books and full history digest on
reversing the independent work order within each run.

## 2b · How to date an omitted payment

Suppose a receiver pays three neighbours together.
Each neighbour must issue at least one payment at its
next opportunity because of that receipt. The group of
receipts containing the original, followed by its
first issue, marks the response in the neighbour's book.
Count its available units from its opening, receipts
and issues. This fixes how many jobs it then buys, up
to the cap of three. A reply is immediate exactly when
one of those jobs pays the receiver.

Match the original and every actual reply by payer,
door and ordinal, checking the carried marks. At least
two positive replies in these trials arrive together
before the receiver pays again. The receiver can use
those replies and a real next issue to close the group.
Checking all three neighbours accounts for the missing
one. The [paired reader](read.py) also checks that the
next observer's three offers were themselves a response
to the preceding one. The comparisons use booked events.
The observers need no way to detect an empty service.

The travelling difference has two operational signatures.
One fewer payer answers. One fewer job is bought when
the receiver has no spare. The same two jobs can leave
different incoming histories behind. Agreement on the
response thus need not identify the path taken earlier.

## 1 · Why the deficit moves

Let $d$ count the missing inputs out of three and $e$
the spendable units left before those inputs. The
register can pay $\min(3,e+3-d)$ jobs. Its outgoing
deficit and remaining spendable stock are exactly

$$
d'=\max(0,d-e),\qquad e'=\max(0,e-d),\qquad
d=d'+e-e'.
$$

If the ready side is $h$, then $3-d'$ payments leave
out the $d'$ sides starting at $h-1$ and stepping
backwards, modulo three. The new ready side is
$h-d'$ modulo three. Thus the omissions follow the
reverse cyclic order whenever they get through.
This follows for any simultaneous input pattern.

With the ordinary opening, the first sending lane
spends its three extra units. The opposite lane starts
with three extra units before its first income. After
that each reserve can only decrease. With all three
incoming payments the next turn is always full.
Tracing any short turn backwards must find an earlier
missing input. On a finite prefix of the stock-four
opening with no later grants, tracing to the start
therefore reaches a collector that cannot send.
This argument is about the payment rule. A step
with zero receipts may leave no local clock mark.
With several missing inputs the counts alone assign
no individual ancestry.

This mechanism gives a simpler explanation of these
readings than an enduring material constituent. The
receiver's work to compensate the gap gives no physical
rest energy. Moving the first door at a different
station can divert it. A continuing species would need
an identifying response across such changes and
independent collisional, charge and spin comparisons.

## From the cut to a complete sphere

The cut uses physical homes 0 through 4095. These are
the last six subdivisions below the same corner child
of the first face, with any earlier digits zero. The
internal side numbering is identical at every level
from six up. A change across the outer edge could still
matter. The [exterior check](exterior.py) treats each
outside input as completely unknown within its service
limit.

Write $N_v$ for cumulative issues at $v$ when its
neighbour is about to send. On side $k$ at that payer,
the cumulative deliveries are

$$
\left\lfloor
\frac{N_v+2-((k-h_v)\bmod 3)}{3}
\right\rfloor,
$$

where $h_v$ is its first side. With an unknown first
side use the bounds $\lfloor N_v/3\rfloor$ and
$\lceil N_v/3\rceil$. Use zero from a collector and
between zero and one per opportunity across a cut.
At the next sending opportunity of $u$ the updated
issue total is the lesser of $N_u+3$ and its initial
spendable stock plus all deliveries so far.
Every operation is monotone in the totals. Starting
both bounds at zero and alternating lanes encloses
the full history.

Fix the first sides within twelve working contacts
of the registers whose books the comparison uses,
counted inside the cut. Allow every other initial
direction to vary. Require matching upper and lower
counts **separately on each incoming side at every
update** through the relevant local prefix. Subtraction
of consecutive totals fixes the ordered arrivals under
either priority rule. This also fixes the local issues.
The computation counts updates only to prove inclusion
of these prefixes. No update number enters the detector.

| Source and test | Books used | Fixed first sides | Longest prefix in words |
| --- | ---: | ---: | ---: |
| 5995, first replies | 12 | 335 | 367 |
| 7133, first replies | 14 | 349 | 849 |
| 7133, both routes and reserve controls | 23 | 400 | 855 |

Every required interval agrees. For placement one the
protected addresses remove no collector in this region
on any level from 6 to 202. The [address checks](../../../../test_paid_returns.py)
compare the contacts directly with the recursive Level
202 construction. The proof transfers the payment
directions, order, local credits and work counts.
Different marks can ride those same payments. The
complete-sphere statement is a prediction on the
specified preparation, with arbitrary outside hands.
We did not simulate the entire Level 202 sphere.

## How the predictions were tested

The search used the unmodified seed 32001 and selected
routes showing consecutive gaps. It gives no incidence
estimate. The source changes, interventions and complete
Level 6 tests followed separate predictions.

* [First test](PLAN.md). All 18 trials agreed with the
  registered readings, including the eighth Level 3
  receiver where an alternative route could compete.
  Changing 1169 restored the third reply at all eight,
  including when all five marks were suppressed.
  The other cut route, from 5995, passed at five receivers.
* [Route test](ROUTES_PLAN.md). All 42 cases above passed.
  Six repeat the original settings. The second group
  of replies was noticed while reading the first test.
* [Complete Level 6](WHOLE_PLAN.md). All five predictions
  held on all 81,920 homes, including four runs with
  seed 92177 outside the 400 fixed registers. All five
  used the five ordinary source marks and ascending
  priority. Each settlement wrote over 701 million
  entries. Reversing independent work reproduced the
  digests and selected originals. The native kernel
  and independent queue checked the final payments.

### Replay

In this directory run `python read.py`, `python detour.py`,
`python exterior.py` and `python whole.py --read` with
assertions enabled. To regenerate from the native law and
compare with the saved records, run `python acquire.py`,
`python routes.py` and `python whole.py`. The last
uses about 700 MB for the tape alone. The tests pin the
SHA-256 of each uncompressed archive, including the
whole-history digests and the local prefixes.

[Source trials](returns.json.gz) · [Detours](routes.json.gz) ·
[Whole Level 6 books](whole.json.gz)
