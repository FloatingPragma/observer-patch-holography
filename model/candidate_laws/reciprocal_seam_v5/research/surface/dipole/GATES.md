# Which local measurements can the neighbours actually recover?

[Protocol](GATE_PLAN.md) · [Reader](gates.py) ·
[Port response](README.md) · [Voltage comparison](WORK.md)

Use the [four preparations and input digests](../README.md#what-was-observed-in-the-simulations).
Read the three mouths, enrolment and reciprocal address
from each owner in the preparation. Reserve its external
contacts for the extra detector. Use the actual enrolled
links, one at a time on fresh replicas. This appointment
is separate from a stationary sibling grant. No moved
stock is granted its old reference.

## How many independent fields reach the gateways?

Consider the centered slow part of a delayed lower
distribution at one home. A neighbouring home presents
an empty port at an enrolled gateway. Its arrival rate
is half the occupation probability at the source mouth.
The coefficient of a slow direction is therefore the
corresponding row of V divided by two. An extra isotropic
delay only multiplies the response by a common scalar.
On this sector a direction orthogonal to the active
rows remains invisible for every such delay.

Two antipodes give opposite directions. Three distinct
unoriented rays are independent. Indeed their unit Gram
matrix has diagonal one, off-diagonal entries ±1/√5
and determinant 1−3/5 ± 2/(5√5), strictly positive.
Count distinct rays and check against the neutral
calibration. The following counts include all refusals.

| Level | No outlet | Rank 1 | Rank 2 | Rank 3 | All three gateways enrolled |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 0 | 5 | 39 | 36 | 53 |
| 2 | 0 | 31 | 157 | 132 | 205 |
| 3 | 2 | 102 | 614 | 562 | 845 |
| 4 | 7 | 382 | 2,466 | 2,265 | 3,557 |

A home with rank r above zero needs at least 3−r
additional scalar settings to resolve the triplet.
Just before the gateway offer at mouth i, offer an
internal seam to neighbour j. Its effect on the reading
is to replace row i by the average of i and j. Subtract
the direct comparison to isolate j. Each adjacent ray
is distinct up to sign from i and from the other four
neighbours. Thus one can always complete the missing
directions. The code selects independent settings from
the measured pilot and checks all resulting minimum
singular values exceed .01. This count assumes direct
readings are already available and the input is in the
slow subspace plus a known uniform part.

At Level 1, home 0 can use port 1 to home 3 port 2,
port 3 to home 16 port 0 and port 10 to home 4 port 8.
The homes without a gateway are 161 and 619 on Level 3,
and 619, 1737, 2212, 2793, 3356, 3414 and 4497 on
Level 4. Internal changes alone cannot make our
external comparison available at those addresses.

## How much information does one active outlet carry?

Choose the smallest active mouth g. Construct a tree
of shortest paths to it, taking the least address among
admissible predecessors. For each v offer every seam
along its path toward g in that order. Then make the
external comparison. Count every launch, including
failure to reach the receiver. Denote the probability
of arrival by hᵥ. A delayed preparation has unknown
occupation probabilities pᵥ.

The direct setting gives p_g = 2h_g. For a path of
length d from v through w, the added first contact
replaces p_w by (p_w+pᵥ)/2. The remaining effect on
w has coefficient 2⁻ᵈ and the remaining path omits v.
Consequently

    pᵥ = p_w + 2^(d+1) (hᵥ−h_w).

The longest path has three internal offers. The
absolute decoder row sums are at most 30. The
[implementation](gates.py) checks this inverse against
explicit v5 tapes for every path. These programs use
single-pass paths and empty neighbours. The charged
links from the internal delay remain present. Blank
links suffice for computing the terminal probabilities
because the fair placement is field independent.
This inference gives no estimate of the extra work
needed to operate or reset the reader.

At stops 24 and 48 repeat the twelve sharp launches.
For each launch reconstruct the full port distribution.
Withhold the direct offer at the second active mouth,
or an alternate path from the antipode if there is only
one outlet. Use the recovered rows to predict the
independently computed signed work contrast multiplied
by 30 through the coincidence relation.

| Largest absolute error | 24 | 48 |
| --- | ---: | ---: |
| Reconstructed port probability | .00000439 | .00000388 |
| Held arrival probability | .00000212 | .00000176 |
| Scaled work contrast | .00000159 | .00000104 |

Stream 72 orders the homes by address for each level,
selected mouth and delay. The 2,118,792 simulated
frequencies include all settings and withheld comparisons
on 6,791 connected replicas. With per-rate risk 10⁻¹³
the radius h is below .000000934. Put ε = 30h.
The three rows have error bounds ε, h+ε/2 and
2ε+12ε² plus the numerical allowance for the last.
These follow from the decoder row sums, the half-
probability final transfer and the product of two
normalized distributions. The two measured delays
concern repetitions of the same preparation. They
give a local three-component response and a way to
share it. Registering positions and relative frames
throughout a volume requires other evidence.
