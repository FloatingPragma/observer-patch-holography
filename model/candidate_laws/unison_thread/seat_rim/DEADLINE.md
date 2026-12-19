# Can the receiver's own deadline select the boundary?

**No for this comparison, even allowing every deterministic grouping
of its three outcomes.** After the [coefficient ambiguity](PAIR.md)
try an inside determined by an actual clock. This is a retrospective
structural test on the original L2-1552002 preparation.

## 2a · At 295, count one local interval

Did 295 send the double to 294 on write 5? If so, did 295 receive a
double from 294 on 6? Count only those questions on its own modular
reference, $\pi/(6\log3)$ per active write. This asks about a local
word and includes ambiguous identities. After settlement compare
with 294's local exterior seat. For nonarrival collapse the inside
possibilities to one symbol. Mix preparation signs equally within
each axis and omit them from this finite register.

| Measured marks per arrival | Seat 294 | Seat 213 | Seat 300 | Seat 221 | No send |
|---|---:|---:|---:|---:|---:|
| Controlled | 38/169 | 16/154 | 9/160 | 0/161 | 124 |
| Ordinary | 11/32 | 2/25 | 1/24 | 0/17 | 93 |
| Independent repeat | 23/97 | 4/97 | 10/123 | 0/125 | 70 |

[Reader](deadline.py) · [Counts](deadline.json) ·
[Preparation and failed timing repeat](../seat_range/EARLY.md)

## 1 · Bound the probability before using any frequency

Write A,B,C,D for the four conditional mark probabilities. The
[local predecessor check](../seat_range/EARLY.md) rules out the other
two choices entering the mark. On 6 the priority at a pair of singles
is zero, with [ballot](../seat_range/read.py) 295,213,300 at 294.
A mark always needs the fresh winning direction 294 to 295. Thus
$A\le 1/2$. With 213 doubled, only the 213 contact can precede 295
at 294. The remaining contact ties at zero behind 295. A mark now
needs two independent directions, 213 to 294 and 294 to 295, giving
$B\le1/4$. Exchanging 213 with 300 gives $C\le1/4$. At 221 all
three contacts tie, so 295 comes first and $D=0$.

All other cells occur on complete runs. Strict winning and priority
inequalities persist on an open set of the fresh errors. The
structural zero ties of equal loads persist with the same ballot.
At each width every seat remains possible. The conditional law of
the mark given the seat is independent of width and sign. Upon
averaging signs the four seats have equal probability on arrival.
Consequently $M=(A+B+C+D)/4\le 1/4$. This conclusion is independent
of the significance or replication of the signed effect.

## 2b · Count the joint symbols

No send, miss and mark have 1, 4 and 3 completions respectively,
and probabilities $1-q,q(1-M),qM$. The [finite bound](GEOMETRY.md)
would be tight only at $q=7/8$ and **$M=3/7$**, impossible. In nats,

$$
 \ln8-S-K=D(q\parallel 7/8)+qD(M\parallel 3/7)
 \ \ge\ -\ln[(1+7\exp(-D(1/4\parallel3/7)))/8] > 0.06028 ,
$$

where D denotes binary relative entropy. Minimize over q after
using monotonicity in M. Here $0<q<1$ with fixed support.
Even a stationary value below the bound fails at the two q settings.
Writing H for binary entropy, the derivative along a fixed-volume
path is

$$
 (S+K)'=\ln((1-q)/q)+H(M)+(1-M)\ln4+M\ln3 .
$$

The last three terms together lie strictly between $\ln4$ and
$\ln7$. Hence the derivative is positive at 0.75 and negative at
0.95. This tests the local paths through the two settings.

### Could a coarser question fix it?

For binary groupings isolating no send requires $q=7/8$ at
saturation. Isolating miss needs $q(1-M)=1/2$, but the miss
probability is at least $9/16$ at both q settings. Isolating mark
needs $qM=3/8$, impossible. Forgetting everything always saturates
and has zero slope.

For any fixed grouping K is affine in q and independent of width.
Yet the [area derivative](GEOMETRY.md) is proportional to
$\Phi(\chi)$, strictly increasing. Indeed
$2\sin^2\chi\,\Phi'=3B-2\sin^3\chi\cos\chi$ vanishes at zero and
its right side has derivative $8\sin^4\chi$. Thus a common positive
area price at two distinct sizes is impossible for this register.

The missing information is precise. One sample from a seat with
balanced hidden polarity has a uniform distribution at every width.
Any fixed readout depending only on that seat and additional noise
independent of the setting has the same limitation. A second
comparison carrying the same polarity can retain a quadratic
response. The next test needs both comparisons available by an
independently defined deadline. This result leaves richer local
words, longer observation, a visible setting, and other openings
open.
