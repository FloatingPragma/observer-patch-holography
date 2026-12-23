# Comparing two clock rates without specifying the angle per crossing

**2a · Observer measurements.** This is a deduction made after the [planned comparison](STOPPING.md). It uses the same simultaneous disks without collecting new data or changing the error allowance. The preparations, detector and eigenbasis are calibrated. The comparison below needs no angle, no value of $P$ and no premise about a physical second. The final law remains open.

## A prediction from the vote alone

Condition on all five measured sign changes and a positive return. At the contact where we mark a vote, the five incoming votes transported into that frame are independent fair signs. Conditional on the winning orientation, sixteen lists are possible, equally likely. Exactly one is unanimous. This remains true given the port questions, the adopted ring and the number of earlier failed returns. Equivalently compare [the two masses for a fixed accepted list](../return_vote/A3.md). This is a thinning of the majority stopping events with retention probability $1/16$.

Now group the returns of the second pass into blocks ending upon a successful majority. The unanimous rule takes a geometric number of those blocks, with mean 16. The memory advances at every crossing. It carries no retained variable from the other ballots, and its movement inside a block depends on the number of passages and the fixed drive. At one gap let $f$ be the mean complex multiplier of a majority block. Independent blocks multiply and the thinning decision is independent of that multiplier. The mean multiplier $g$ of the unanimous sequence must satisfy
$$
 g=\frac{f}{16-15f}.
$$
The argument would still work with an unknown common distribution of phase advances within each block if the same independence held. In particular it uses neither the two individual success rates nor the interval between consecutive returns. A decision correlated with the orientation of the memory could invalidate the prediction.

## How much of the ratio is resolved?

**2b · Shared events.** More generally, suppose the slower service takes an independent geometric number of identical faster blocks with mean $R$. For nonzero $f,g$ this gives
$$
 g^{-1}-1=R(f^{-1}-1).
$$
It is the ratio of *mean exposures* when block lengths have a finite common mean independent of selection. It need not be the ratio of calendar durations. The record comparisons alone do not force geometric thinning or independence.

Apply the substitution $w=z^{-1}-1$ to the [confidence disk](PAIRED.md) $|z-c|\le r$. With $d=|c|^2-r^2$, complete the square. For $d>0$ the result is the disk of centre $\bar c/d-1$ and radius $r/d$. For $d<0$ it is the exterior of the disk with the same centre and radius $r/|d|$. If $d=0$ discard this bound. The minimum and maximum of $|w|$ follow by distances to zero. Divide the lower magnitude for $g$ by the upper magnitude for $f$. For an upper bound exchange the roles of the limits. Intersect across all three modes. If one multiplier vanished then both would have to vanish, excluded by the faster panels. If $f=1$, $g$ would also be one. Use only informative denominators.

The [calculation](ratio.py) gives conservative bounds rounded outwards.

| Homes | Lower bound on $R$ | Upper bound on $R$ |
|---:|---:|---:|
| 20 | 4.67 | 1,073 |
| 80 | 1.25 | Unbounded by this check |

Both comparisons distinguish the services even after dropping the angle calibration, under the stated block hypothesis. Neither verifies the particular integer 16 to useful accuracy. The much sharper test against the other specified return law uses the full calibrated predictions. These are different questions about the same trials.
