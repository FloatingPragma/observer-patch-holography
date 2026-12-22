# Two incoming transfers and two outgoing payments

**Observers 1 and 2 each receive a signed deviation, record their joint
disappearance on tick 2, then pay half a unit on tick 3.** Observers
5 and 3 each receive it on their first tick. The same payments can
occur without a meeting. The source records distinguish the cases.

[Native calculation](meeting.py) · [Receipt](meeting.json). Run from
reverse-engineering-reality with

~~~sh
.venv/bin/python -B -m model.candidate_laws.duet.openwave.meeting
~~~

## 1 · Preparation and work

Use the complete L0 [Duet](../SPEC.md) sphere. Place opposite deviations
\(s=a_0-1=\pm1\) and \(-s\) at 0 and 9 with singles elsewhere. The
path 0–1–2–9 has three edges. The ends have neither an edge nor a
common neighbour. This distance counts contacts. All hands start in
\(e_4\), all seams blank. Give each path home 3.5 reserve units and
all other homes 3.

| Record | Question | Observed change |
|---|---|---|
| A | 0→1 load | \(s\) arrives, both reserves fall to 3 |
| B | 9→2 load | \(-s\) arrives, both reserves fall to 3 |
| C | 1–2 load, setting 0 | Both become single, both reserves rise to 3.5 |
| D | 1→5 reserve | 5 receives half a unit |
| E | 2→3 reserve | 3 receives half a unit |

Each of the three load records leaves \(-s\) on its seam in increasing
address order. The approaches spend two units. The [pair release](PAIR_ENERGY.md)
adds two units, one retained on the middle seam and one paid out.

## 2a and 2b · Local clocks and branch probability

Match **all** initial questions through A at 0, B at 9, ACD at 1,
BCE at 2, D at 5 and E at 3. Require both ready on each, and work 3
then phase 4 wherever the law asks. The incoming choices are both
0 for \(s=+1\) and both 1 for \(s=-1\). Each directed payment uses
setting 0. A and B may occur in either order, as may D and E.

For each of the four orders divide each setting probability
(\(13/1200\) for load, \(1/600\) for reserve) by the probability of
touching any home with a pending question. This sums arbitrary
intervening offers outside those homes. They cannot change any pending
input. Multiplying along each order and adding gives
\(2197/821224687500\). Multiply by the five native conditional
detector weights in the receipt. All are positive. On the upper
doublet each [turn](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py) has eigenphase separation
\(\pi/6\), so the amplitude to retain \(e_4\) after at most two turns
has modulus at least \(\cos(\pi/6)\). Work filtering there is scalar.

| Signs at 0, 9 | Full branch probability | Halves received at 5, 3 |
|---|---:|---|
| +, − | \(3.94278\,10^{-10}\) | 1, 1 |
| −, + | \(3.06655\,10^{-10}\) | 1, 1 |
| Like signs | \(8.70524\,10^{-10}\) | 0, 0 |
| Opposite, both held | \(1.64103\,10^{-9}\) | 1, 1 |

These are calculated probabilities of specific records. Reversing signs
keeps C's setting fixed and changes the phase tag probability. Like
signs arrive but remain at C, with both reserves empty above the floor.
Reversing only the incoming settings keeps the signs at their sources.
The original spare halves then fund D and E. Only the matched histories
identify the release. This establishes a possible encounter and usable
work. The [minimum-reserve proof](ENCOUNTER.md) gives almost-sure
cancellation without selecting these paths. Radiation, particle
species and a physical range remain open.
