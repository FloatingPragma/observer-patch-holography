# How far can two tasks meet their sign?

**Five working contacts on this Level 202 meter.** Receiver 32676953
reads its third receipt, can pay twice and holds the entire signed
change together with its three neighbours. Six prepared routes attain
the bound. No distant receiver can do this for both signs under the
same rule. The sign stays near the receiver when both tasks go on.

These are results for level-indexed repair v0.1. The final law remains
open. Contact distance counts links between working registers. Neither
a physical length nor a proper duration has been assigned.

## 1 · A bound that allows several parts

Start with the [calibrated three-valued meter](../../particle_identification/charge/README.md)
and any of its 36 working registers W with nonzero stock coefficient
\(q_W\). W has one resident. Every other working register has zero or
one. Allow every initial door. Compare to that same opening without
the two simultaneous grants to W. After the grants let ordinary repair
run without further funding.

At a proposed receiver D at least two contacts away, require two
payable tasks together and **zero signed change at each station**
outside D and its immediate working neighbours. Inside, allow any
distribution including opposite contributions. No time limit applies.

The [two-walk argument](BOUND.md) still works. A vacancy or collector
would have taken away a task. Write \(a_{uv}\) for the number of
payments from u to v, and \(I_u,O_u\) for the incoming and outgoing
totals. Require at every station

\[
 I_u-O_u=2([u=D]-[u=W]).
\]

Outside the four allowed stations also require

\[
 2q_W[u=W]+q_u I_u-\sum_v q_v a_{uv}=0\pmod 3 .
\]

All payees of W have zero coefficient and W lies outside the region.
Thus \(q_W O_W=0\) modulo three. Each door of W paid the same positive
number \(n\) of times. As in the two-walk proof, each directed count
is at most \(n\), the two directions differ by at most two and
\(n\le3(d-1)\) for collector distance \(d\).

Only the 36 priced registers and their working neighbours can ever
change the meter. That gives 85 possible reporters. The total sign
\(2q_W\) is nonzero, so D must be one of these or one contact from
one of them. The [finite check](maximum.py) keeps 148 registers including
one further layer. At the outer edge, traffic across working contacts
is free. Only real collector edges forbid payment.

The [count solver](../../particle_identification/charge/transfer/second/extension/reunion.py)
lists cyclic outgoing triples and all allowed incoming counts. It
removes rows that disagree on a shared edge, tries each surviving W
row and splits remaining ties within two contacts of W. It can leave
incompatible rows farther away. Every actual flight passes these
necessary tests.

| Upper limit on n | 0 | 6 | 12 | 18 | 24 | 30 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Pairs of W and D beyond five contacts, all excluded | 297 | 552 | 762 | 510 | 726 | 225 |

Closer in, 24 pairs survive at distance two, 24 at three, 3 at four
and 12 at five. **At each of the 45 remaining destinations every
surviving source gives the same sign.** This excludes a comparison of
opposite launches reaching one receiver under these conditions. It
leaves room for distributed launches, different references and larger
regions. Bernhard’s [seven consecutive handoffs](../../particle_identification/photon/static_response/mass_support/charged_probe/packet/modes/README.md)
use one payable unit, a funded bypass and a different terminal meter.
Handoffs there can also revisit a station.

## 2a · What the receivers read

Use the [planned openings](RANGE_PLAN.md) on the [21 residents](reach.py).
The exterior is empty. W pays U and V. U pays back, letting W pay Z.
The extra arm goes from N through F, G, H, G, I, G, F, N to Y.
D hears Q, pays T, then hears P and T in either order. The first
three jobs priced on separate copies at D cost **0, 0, 1** further
grants. A vacant T or admitting the second grant only after the first
run clears removes the double release.

| W | D | P | Q | T | Launched sign and reading at D |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 32674362 | 32676953 | 32676930 | 32676940 | 32676958 | +1 |
| 32674394 | 32674425 | 32674412 | 32674430 | 32674402 | −1 |
| 32676894 | 32670721 | 32670726 | 32676864 | 33358336 | +1 |
| 32676938 | 32676887 | 32676884 | 32676880 | 32676882 | −1 |
| 33360896 | 32674323 | 33360908 | 32674332 | 32674326 | −1 |
| 33360904 | 32674381 | 33360946 | 32674382 | 32674392 | +1 |

Each of P, Q and T reads the opposite of D's sign \(s\). The sum
is \(s-3s=s\) modulo three. D next pays P and Q. Each holds one
task and reads \(s\), T reads \(-s\) and D clears. After P and Q
pay, those three readings remain while the region has no available
work. The reunion establishes neither stable transport of the sign
nor an electric response.

## 2b · Who can tell what was launched?

The [reader](reunion.py) matches each payment by payer, recipient and
occurrence on that contact. Starting at D's third receipt, take every
earlier entry at both ends of each matched payment until the list
stops growing. The same 34 payments result on all six routes under
both receiving priorities. The counts pass the bound with the four
stations allowed and fail with D alone. A separate comparison on
held copies measures the stock and next door of every resident from
the prices and tickets. Those measurements give the same signed
changes as adding the prices of the bilateral payments.

Try every unordered placement of the two grants on the 21 residents.
D's first three receipts and intervening payment match WW for seven
of the 231 placements. Comparing the complete journals at D, P, Q
and T leaves the same seven. WW, XK and XE have the launched sign.
VK, ZC, CK and NL are neutral. **ZC gives the same journals through
clearance at every register within three contacts of D.** Either U
or Z four contacts away separates WW from all six alternatives when
compared with D.

After inspecting the unmarked records we [fixed a second test](WITNESS_PLAN.md)
with one mark at V and another at Z. Each of four observers can now
identify WW on its own first positive receipt in the tested set. The
table gives the number of matching placements including WW. The last
two columns hide one mark in the received word. Removing the marks
altogether reproduces every unmarked payment.

| Reader | Required payer | Both marks | V visible | Z visible |
| --- | --- | ---: | ---: | ---: |
| D | Q | 1 | 21 | 13 |
| P | K | 1 | 2 | 2 or 5 by priority |
| Q | Y | 1 | 27 | 15 |
| T | D | 1 | 21 | 13 |

The rule depends on the opening. With serial grants the first receipt
at each reader carries only V. With T vacant or a [changed first door
at V or Z](DONORS.md) feeding W, D still sees both marks from Q.
It now pays after the second receipt, too early for the forecast.
A mark records contact with a source. The two marks cannot establish
that the same two objects survived the journey.

## 2a and 2b · What changes with level?

The [scale test](SCALE_PLAN.md) fixes the internal contacts and cyclic
order, requires three working contacts at every role and retains only
placements with W to D distance five. On complete placement 1 spheres
try each lane-zero W and each choice of the door to U. The internal
orientation then fixes the other roles. Count all grounded ternary
stock profiles on lane zero with \(q_W=1\). Lane one has zero price.
The sum of the three neighbour prices at each working lane-one
register must vanish modulo three.

The 34 tickets force the desired changes exactly when

\[
 q_P=q_Q=q_T=1,\quad q_X=-1,\quad q_A=q_C=q_N=q_E=q_G=0.
\]

P, Q and T each receive once and pay D at zero price. A and E receive
once, C and N twice. Their payments cost zero. H pays G once so G
must have zero price too. K pays X and P, forcing the value at X.
Conversely these prices cancel every other change. W counts three
units including its return, X receives three times and D pays T once.

| Level | W always zero | Pattern excluded after normalization | Choice of meter matters | Pattern forced |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 0 | 0 | 0 | 0 |
| 2 | 4 | 556 | 32 | 0 |
| 3 | 0 | 31 | 3044 | 0 |
| 4 | 4300 | 8739 | 0 | 28 |

These are placement counts. Level 1 lacks this layout. We ran one
representative of each nonempty normalized class under both priorities,
12 complete-sphere releases. Each reproduced the 34 directed payments
by role. On Level 3 with W = 0, one allowed meter gives D = 147 a
reading of −1, another gives zero on those same payments. On Level 4
with W = 60, every normalized meter in this class gives −1 at 413
and +1 at 402, 388 and 414. Neither a universal scaling rule nor the
existence of this pattern only on Level 202 follows.

## Reproduce the comparisons

From this directory run `python -IBS maximum.py` for the bound,
`python -IBS reunion.py` for the [unmarked](range.json.gz) and
[marked](witness.json.gz) books and `python -IBS spheres.py` for
the [complete spheres](small_range.json.gz). For native reacquisition
run `python -IB purchase.py` with and without `--marked`, then
`python -IB spheres.py --native`. The [Level 202 driver](purchase.py)
compares collars of four and seven contacts. The [sphere driver](spheres.py)
also checks every working contact against the native chart.
