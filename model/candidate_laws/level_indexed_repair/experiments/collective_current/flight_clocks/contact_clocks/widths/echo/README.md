# A single receipt distinguishes three return times

**Register 0 reads whether a route used one, two or three returns.**
The short and long signals follow the same first and last contacts.
Without a reference pulse the receiving station sees the same entries
through all three arrivals. With a fixed reference the first receipt
back at 0 distinguishes the three alternatives in all 60 marked tests.

These are paid records of level-indexed repair v0.1. Counting in
return units uses [repeatable delays on the same contacts and intake
widths](../README.md). The measured order and coincidence table stand
without a time conversion. The connection to physical proper time and
the final law remain open. [Plan](PLAN.md) · [Native runs](echo.json.gz)
· [Separate reference calibration](reference.json.gz)

## 1 · Two independent paths

The [next comparison](SERIES.md) puts two switches in each path.
Observer 0 can tell when two short delays replace one long delay.
The measurements fix the relative spacing for additive responses.

On the complete Level 0 sphere put one unit at every working register.
Give 0 one spare. It pays h, the second reporting station. The table
gives the two centres, S and R, and the two leaves at each centre in
order after the door back to h.

| h | S | S leaves | R | R leaves |
|---|---:|---|---:|---|
| 11 | 14 | 13, 29 | 18 | 31, 17 |
| 5 | 16 | 19, 27 | 8 | 25, 7 |
| 3 | 6 | 9, 21 | 12 | 23, 15 |

To set length k, point the centre k−1 doors before its door to h.
Each leaf points to its own centre. A single surplus now returns
directly or after one or two visits to leaves. The visits cost two
additional payments each. Choose both starting hands before the run.
No later grant or timing decision enters.

**Solo calibration.** Leave h with its one resident initially and
point it to the arm under test. Trace its first receipt from 0, the
issue from h to the centre, each leaf visit and the returning payment.
Each intake on this path has width one. The [ticket reader](read.py)
checks every directed step in the seven-station group. Under the
[delay calibration](../README.md), summing
\(d_{ab}=\lambda+\phi_b-\phi_a\) cancels both endpoint terms since
h starts and ends at width one. A chain of \(2k\) immediate payments
therefore measures k units of \(2\lambda\). This uses the same delay
assignment on the one-resident preparation as in the multi-unit
calibration. The timing argument needs immediate forwarding, which
holds here because every site already has a resident.

In all 324 solo S tests the compact book at h through the second
receipt is unchanged across k with the other settings fixed. Its
two received peer stamps are zero. The same holds in the 108 added
solo R controls. A deterministic reading of those entries, without
the starting hand at the centre, cannot distinguish the durations.
The pooled calibration uses the other books.

## 2a · What 0 learns from the first returning ticket

**Paired test.** Give h an extra resident grant so that on hearing 0
it pays S and R once each. Its third door leads back to 0.
The two arms have no other activity before their responses. Each
visit to a leaf adds one outgoing and one returning transfer under
the same forwarding rule. The first arm to return lets h pay 0
immediately. When both arrive together, both receipts precede that
issue at h, regardless of the order in which the receiver files them.

Fix R at two returns. With h = 11 the ordinary source bit 16 starts
at S = 14. At **credit one** 0 can read both the bit and the latest
credit of 11 on the first 11 to 0 ticket. The three possible reports
are as follows.

| Credit of 11 delivered to 0 | Signal bit present | S relative to R | Solo S duration in return units |
|---|---|---|---:|
| 2 | yes | earlier | 1 |
| 3 | yes | same intake | 2 |
| 2 | no | later | 3 |

The signal bit marks the arm only. It never gives k. At h = 5 the
ordinary bit is 1. At h = 3 moving bit 4 from 26 to 6 enables the
same reading. The detector at 0 gets no other books or setting k.

## 2b · Independent checks and limits

Across all nine pairs of lengths, h can read the ordering or tie from
the payers and its intervening issues. On all 324 paired runs 0's
delivered report says three exactly for ties. On the 180 marked runs
it also gives the signed comparison, including the 60 middle-reference
cases. With marks muted, or at 3 with ordinary sources, equal returns
are still identifiable. The two unequal orders both give stamp two.
The distinction between two and three is already present in native
clock reports. It needs no added timing field.

Both seed settings and both receiver priorities are included. When S
already holds a source, the ordinary and tagged settings coincide.
The counts describe a finite menu with repeated controls. They do
not represent independent statistical draws. The instrument gives
the duration of the **solo** signal from a comparison with another
path. A joint arrival ends at width two, so the endpoint contribution
to a paired duration can differ. No equality of those contributions,
conversion into seconds or external light speed is assumed.

[Reading a travelling phase](PHASE.md) answers a separate question
on the busy openings. It uses a supplied calculation on paired books.
The experiment above uses only the first actual ticket and its report
at 0.

## Replay

Run here with Python 3.10 or later. [Acquisition](acquire.py) also
requires NumPy, Linux and a C11 compiler. It checks all 756 settlements
against the scalar service and a reversal of independent work. The
archive includes the complete compact journals, both received clock
histories and a fingerprint for each run.

~~~sh
python3 -IBS read.py
python3 -IBS pulse.py
python3 -IB acquire.py
~~~
