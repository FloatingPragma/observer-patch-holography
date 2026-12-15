# What is the lowest charged addition on this circuit?

## Electrical and occupation records

Use the [binary order circuit](../port_crossings/TREE.md)
on the 768 ordered seats. A completed transfer carries the
parity of the intervening occupied seats. A double occupancy
on an exchange contributes the sign that makes its diagonal
price the sum of the two one-seat prices. Hence the joint
generator acts by the exterior powers of the one-seat
propagation. The same rule acts at the closing link.
The [circuit checks](test_circuit.py) compare the routed sign
on every connected pair with the background spectators.

Book a balanced electrical tree with one leaf per seat.
Use the filled B contacts and empty A contacts as reference
occupations. For a subtree of k seats with r reference stocks
and n observed stocks use field 3(n−r), conjugated on the
other arm. The parent reading adds those of the children.
The steady charges that implement the reference and the
source connection at the root are supplied. Put a
[matched rail](../matched_supply/SUPPLY.md) of length
max(r,k−r) on each proper subtree. The maximum length is
192. Position |n−r| covers the entire allowed range.
[Each checked length](test_circuit.py) admits the payment
and inverse for every step and its reflection. On the root
feed a single excess needs length one. Use the same rule
on detector branches with the reference of that apparatus.

Each tip has the zero-bias contact and its one compensating
supply. Include those writes on moving into or out of a tip.
The [extra supply test](PARKING.md) changes the diagonal
energy. It uses a separate rail per seat and an additional
joint transfer. The route and all supplies must leave no
distinguishing record of paths with the same final word.
This specifies simultaneous whole operations. Neither a
scheduled realization on an archived sphere nor the cost
of building and resetting the controller follows.

## Energy at fixed inventory

After the B sign change, each contact eigenvalue r gives a
pair of lines ±√(r²+g²|D|²) for every discrete phase, as
in the [wave calculation](READING.md). On A the home and
tip blocks have diagonal g and off-diagonal −g times the
bearing adjacency divided by five. By the
[angular spectrum](../port_motion/ORDER.md) every eigenvalue
is positive. The lowest is

    z = g (1−√((1+1/√5)/2))

with multiplicity two. The smallest positive energy on the
circuit occurs at D = 0. Fill all 384 negative lines.
Distinct occupied modes add their prices. The minimum
increase for one more stock is z, on the two equal home
and tip columns of the lowest pair. Diagonalizing the full
circuit independently gives .1172985808 and a next distinct
price of .3281292728. This statement concerns this inventory,
electric convention and chamber. It excludes other species
and the parked reservoir from the variational domain.

## Can that reference take the same prepared charge?

The [ramp](ground.py) starts with B full and A empty.
After each of 1024 increases of the bridge multiplier to
the regularized beta integral I(j/1024,9,5), run one
exposure. Use the same setting on every bridge. The
calculation factors the propagation by phase and angular
line. Every column receives every change. The detector
has no access to the factors. Projecting each final column
on the positive lines for an audit gives a combined norm
below 5 × 10⁻¹⁰ in floating point. The 16-step control
exceeds 2 in this norm. Its square is the expected number
outside the negative lines, so it need not be below one.

Let J feed the same donor column uniformly into all A
contacts. HJ = JM since the two inputs to each B cancel.
Throughout the ramp the uniform A columns remain empty.
In two exposures a coupling g between the donor and this
combination transfers every donor column v as
−i J exp(−2iM)v. The coupled background evolves freely.
The [check](test_circuit.py) uses the entire 24-column
identity. The activated donor and receiving contact have
equal prices, and switching the equal feed has zero mean
cost at both boundaries.

At release give every Aⱼ the phase exp(iqj), keeping B
unchanged. In the measured mode the incident A column
comes from the empty uniform mode and the donated stock.
B retains its local mode. Other modes at the detector
are orthogonal. Their correlations with B survive in
the blank and loaded copies and cancel on subtraction.
Both sides recover motion prices inside .115 to .120 and
all 126 reserved components agree on this preparation.

| Change on the reference alone | Phase units |
| --- | ---: |
| Switch on contacts at zero bridge | −301.592895 |
| Ramp the bridges | −214.179350 |
| Nonzero phase impulse | +312.006234 |

The nonzero impulse removes the mean bridge contribution
on a translation-invariant reference. It changes no
diagonal mean. The addition starts on A and has zero
bridge mean. It contributes no extra impulse work. The
[ledger](parking.py) also checks the switch and recovery
on the separate abrupt release. The carrier, supply and
observer logic outside these comparisons have their own
energy obligations. The table gives no laboratory bill.
