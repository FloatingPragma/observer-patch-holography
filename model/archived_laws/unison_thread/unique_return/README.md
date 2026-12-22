# Eleven first returns to one observer

**Observer 794 receives the same double back six times and the same
vacancy back five times.** On the ordinary Thread sphere L3-1573003
one shared count certifies identity. From there 794 can pair its own
departures and returns, including a trip lasting 418 local write
intervals by close labels. The other observers can check the
identifications independently at settlement.

[Retrospective plan](PLAN.md) · [Receipts](view/receipt.json) ·
[Reader](read.py) · [All results](returns.json) · [Tests](test_read.py)

## 1 · When does the next arrival give back the same carrier?

The [original settlement](../compass/REPLAY.md) has 1,280 homes,
1,400 active writes and 183 strict repairs. No route, wait or
marker was assigned. The active records delivered at seals 1448
to 0, 1444 to 1279 and 1443 to 794 agree. First count the vacancies
and doubles at each close from the reports on those deliveries.
Close 366 is the first with exactly one of each, at 889 and 504
respectively. This count uses shared data. We have no evidence
794 already knew the count at close 366.

For a local contact word $27a+9b+3x+y$, $a,b$ are the local and
peer loads before the contact, $x,y$ the respective loads afterwards.
The [paired reports](../ranging/packet.py) obey the balanced split
at every contact. Two singles remain singles. When a vacancy or a
double meets a single, the signed deviation stays or trades places
with the single. Like deviations stay in place. A vacancy meeting
a double leaves two singles. Hence neither count can increase.
After certification any later transfer in of a given sign must
carry the unique deviation of that sign. An earlier cancellation
would make such a transfer impossible.

Use $q=-1$ for a vacancy and $q=+1$ for a double. After the
certificate, 794 scans only its own contact words and partners
in slot order. For each sign separately it pairs a transfer out
with the first transfer back. The local signs at close are
reported separately and play no role in this pairing.

| Carrier | Transfer out | Transfer in | Peer displays it and keeps it |
|---|---:|---:|---:|
| Vacancy | 12 | 28 | 30 |
| Double | 68 | 52 | 50 |

**Controls.** Without the count, a vacancy leaves 794 at write 9.
Another vacancy arrives on 10 while the one sent returns on 13.
The vacancy sent on 26 cancels at 709 against 754 on 31, before
the next arrival on 33. After certification, the vacancy sent
on 795 is visible at contacts on 796 and 799, and returns on 830.
Replacing the return with a display or exchanging two charge labels
fails the independent path comparison.

## 2a · What does 794 measure?

We selected 794 after seeing the local return counts. Of 1,280 homes,
58 see both signs return. The numbers with zero through five returns
of their less frequent sign are 1,222, 39, 13, 2, 3 and 1. Only 794
has five. This is a retrospective example with no population or
significance claim. The [plan](PLAN.md) fixed the path comparisons
after this choice.

Each endpoint below gives the local write and slot (0 to 2). The
gates give the outgoing and incoming neighbors. $D$ counts intervals
between the two local closes, at the ordinary
[reference](../compass/LATE.md) of $\pi/(6\log 3)$ per active write.
$n$ counts transfers on the shared path and $R$ is the largest
shortest graph distance from 794 on that path. Both require the
other homes' reports.

| $q$ | Out | Back | Gates | $D$ | $n$ | $R$ |
|---:|---:|---:|---|---:|---:|---:|
| +1 | 632.0 | 635.2 | 817 → 797 | 3 | 8 | 3 |
| +1 | 636.0 | 639.0 | 817 → 817 | 3 | 6 | 3 |
| +1 | 639.2 | 641.0 | 797 → 797 | 2 | 2 | 1 |
| +1 | 642.1 | 1060.0 | 797 → 797 | 418 | 614 | 40 |
| −1 | 785.1 | 786.2 | 817 → 817 | 1 | 2 | 1 |
| −1 | 787.1 | 792.0 | 797 → 797 | 5 | 6 | 2 |
| −1 | 792.1 | 793.0 | 817 → 817 | 1 | 2 | 1 |
| −1 | 793.2 | 794.0 | 797 → 797 | 1 | 2 | 1 |
| −1 | 795.0 | 830.2 | 817 → 797 | 35 | 50 | 10 |
| +1 | 1060.2 | 1066.1 | 795 → 795 | 6 | 10 | 3 |
| +1 | 1067.0 | 1069.2 | 795 → 795 | 2 | 6 | 3 |

The first arrivals at 631.2 and 785.0 have no preceding local launch
in the certified interval. The final departures on 831 and 1070
both use 817 and never return. 794 sees the double four more times
without taking it. At 639, 792, 793 and 1060 a return and a new
departure share one write. Slot order matters even when no
duration can be assigned to a slot.

## 2b · What can all three recipients check?

The [shared trace](read.py) follows the successive contact on the
current home or, after transfer, the next slot on the receiving home.
It checks every intermediate contact and every active read. From
close 366 the vacancy visits 3,231 contacts including 1,572 transfers
and the double 3,249 including 1,584 transfers. They cancel against
each other at write 1400 in slot 2 at both 418 and 419. The
[reverse check](test_read.py) starts at that contact and recovers
every excursion. Each trajectory digest covers chronological rows
of five little-endian signed 32-bit integers giving write, sender,
sender slot, receiver and receiver slot.

For a first return the intervening path avoids 794. Between 817
and 797 the shortest path avoiding 794 takes four transfers. The
two different gates therefore force at least six including departure
and arrival, and the path must leave the nearest neighbors. A
same-gate return allows two and can stay at graph radius one.
These are topological bounds. The two observed different-gate
paths use eight and fifty transfers.

**Which hand?** The [exchange](../../unison_loom/law.py) carries
the hand with the signed deviation on every moving odd split.
There is no like encounter in the certified interval. A travelling
hand can rotate and undergo the recorded interactions. The
[Thread read](../law.py) requires a changed home ending on a single,
so neither travelling hand is read or [reset](../../unison_weave/law.py)
on the way. At cancellation the hands stay at their respective
homes and produce active signs + at 418 and − at 419. A sign at
794 after a departure belongs to the single left there. If the
carrier stays through close there is no active sign there. Thus
the transport rule establishes continuity from close 366 and
the signs do not supply a travelling identity tag or a separate
proper-time reading at each return. Earlier ancestry remains open.

## What the elapsed labels exclude

Conditionally place each contact inside its own unit write interval
on 794's clock. With slot phases otherwise free, use the closed
envelope $[\max(0,D-1),D+1]$ for the duration. This relaxation
ignores shared ordering constraints between different trips.

* A common duration at fixed gates and charge needs extra absolute
  error at least $\max(0,(D_{\max}-D_{\min})/2-1)$ by intersection
  of intervals. The two double trips through 797 in both directions
  require 207 additional writes. Pooling both charges raises this
  to 207.5. The two trips through 817 then 797 require 15 when pooled.
* A common duration $\beta$ per transfer with no other delay requires
  $\max_i(D_i-1)/n_i \le \beta \le \min_i(D_i+1)/n_i$. The bounds
  are $17/25$ and $1/2$, incompatible. Allowing extra trip error
  $e$ requires $e\ge (n_jD_i-n_iD_j)/(n_i+n_j)-1$ for every pair
  by comparing the lower endpoint of one with the upper of another.
  The 614 and 8 transfer trips force $e\ge440/311$. The choice
  $\beta=421/622$ attains it in the independent envelopes.
* With arbitrary nonnegative waiting, $\beta\le1/2$ still holds.
  The long trip then needs at least $417-614/2=110$ writes of
  additional delay. This too is sharp in the relaxed envelopes.

These exclusions apply to equal gate durations or equal transfer
costs under the specified local clock. Variable routes, waits and
per-transfer times remain possible. The records give a direction
through labeled gates and an elapsed local count. A physical length,
a free propagation speed, a species or mass, a 3+1 geometry and a
gravitational response all require additional comparisons. See the
[short relay experiments](../repeated_return/README.md) for two
direct readings on different hands and the [independent electrical
test](../radial/LIGHT.md) on a different settlement.

## Replay

From the repository root the compact replay checks the extracts
and all comparisons. The source archive is needed only to repeat
the original delivery audit and extract 794's records.

```sh
m=model.candidate_laws.unison_thread.unique_return
d=model/candidate_laws/unison_thread/unique_return
python -m "$m.read" | cmp - "$d/returns.json"
python -m pytest -q "$d"
```

With the original [Compass archive](../compass/view/manifest.json)
available, regenerate in a fresh directory. This also compares all
three full deliveries and the earlier [ranging extract](../ranging/packet.py).

```sh
scratch=$(mktemp -d)
python -m "$m.packet" ../runs/thread-compass-157 "$scratch/view"
cmp "$scratch/view/receipt.json" "$d/view/receipt.json"
```
