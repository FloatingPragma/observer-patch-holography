# Can each side weigh its own signal without a parked donor?

**One whole transfer gives a local kinetic reading on each side.**
At zero bias the added lower gives .0405537 to .0405702 phase
units. The vacancy gives .0405543 to .0405708. These estimates
use occupation differences and a neutral calibration. They use
neither the pair energy nor the other side's reading.

In a separate comparison the two local counters predict the
price of reversing the transfer. With different initial fields
the two prices can differ by more than a factor of six. Halving
the measured total then misses both independent work readings.

| A and B fields | From left tip oscillations | From right tip oscillations | Measured reversal line |
| --- | ---: | ---: | ---: |
| 0, 0 | .04056219 to .04056221 | .04056219 to .04056221 | .08112439 to .08112441 |
| −1, 0 | .01376607 to .01376612 | .04056219 to .04056221 | .05432828 to .05432831 |
| 0, 1 | .04056219 to .04056222 | .06638029 to .06638031 | .10694249 to .10694252 |
| 2, −1 | .09122766 to .09122768 | .01376607 to .01376612 | .10499375 to .10499377 |

Intervals round outwards. The tip oscillations infer the lower
line of each specified contact from its splitting and orientation.
The kinetic reading additionally tests the [matching condition](DISPERSION.md)
at equal fields. The [instrument definitions](JOINED_READINGS.md)
give the uncertainty and the separate work comparisons.

## One transfer and two local clocks

* **1 · Substrate.** Join A,B,A on the left to B,A,B on the
  right. Each contact has a home and a tip. The [closed chain](closed.py)
  uses six ordinary lowers on twelve seats. Initially each B is full.
  Every backbone link has a [matched supply](SUPPLY.md). No tip does.
  Use the same contacts, signs and orientation on both halves. A
  whole home exchange across the central link adds a lower at the
  left A and leaves a hole at the right B. Hold the central bridge
  during free release.
* **2a · Observer measurements.** The adjacent A and B compare the
  reciprocal field and local click probabilities at matched counts.
  The left sees an excess and the right a deficit, each measured
  against a fresh run without the transfer. The bridge can also
  compare the transferred alternative with the blank coherently
  and report an interference sign. A recorded transfer and a
  coherent reversal use separate trials.
* **2b · Shared records.** Match the input ports, field setting,
  choice of whole or split transfer, exposure counts and terminal
  outputs. Every occupation prediction and reversal includes the
  filled background. Counts run from release on the participants'
  own matched counters. The long-wait stability is supplied.

## Why these are the two legs of the same experiment

Number the seats from 0 to 11 along the chain, homes first in
each contact. The transfer from 6 to 4 crosses the central
relay. After k transfers the two outward fields along this cut,
oriented left to right, are −3k and 3−3k. The left has 2+k
lowers and the right 4−k. The electric readings change by
opposite amounts at the ends. For each k = 0, 1, 2 the free
release preserves those numbers. Its respective occupied
sectors have 225, 400 and 225 words. All 924 six-lower words
are included when constructing the operators.

Write a and b for the positive tip increments. On the right
complement each of the six occupation bits. Intervening
parities then reverse the sign of a bridge hop. The opposite
initial bridge orientation compensates that sign. At a contact
a filled B with a hole has the opposite tail field to an A
with the same added occupation at the mirrored bias. Direct
substitution of the four local words gives the original contact
with exchanged A and B costs and an additive −2g−b for each
physical B, or 2g+a for each physical A.

Consequently the restricted joint generator in the complemented
basis is the sum of the two three-contact generators on their
respective factors, plus (a−2b−2g)I. The right uses b where
the left uses a and vice versa. The constant is the same before
and after transfer. The [operator comparison](complement.py)
checks every entry of all three restrictions at the four
preparations. This accounts for a hole with the opposite
electric change without introducing a second material label.

## What survives a change of zero?

Add a charge price u to every lower. All six-lower comparisons
are unchanged. The price assigned to an addition rises by u and
the removal price falls by u. The kinetic increments, local
splittings, component work relative to specified storage and
the joint line survive. An extra price on transfers between
the halves changes the reversal line. The [signed control](JOINED_READINGS.md)
distinguishes these two changes.

The matched result is an operational energy of the selected
charged mode in this apparatus. Identifying that mode as a
physical electron would also require an independent particle
dictionary, transfer of the frame and clock and a physical
energy calibration. These finite records do not supply them.
