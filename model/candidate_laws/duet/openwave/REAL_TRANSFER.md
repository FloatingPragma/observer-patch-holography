# Can a unit separate into two halves if the transfers are real?

**An exact half cannot appear in any region after a finite
sequence of Duet payments from whole initial readings.** This
holds even if each load transfer can take any real value consistent
with the two endpoint bills. A reversible unit probe through a
single forces the crossed signal to be a whole number. With a
finer payment grid the same two gates can register separated halves.

[Lean proof](RealTransfer.lean) · [Experiment](real_transfer.py)
· [Receipts](real_transfer.json) · [Exterior phase test](RIM_PHASE.md).

## 2a · What two receivers can distinguish

Take the 20-home sphere with $Q=19$ everywhere and blank edges.
At 0 put a source of sign $s=\pm1$. At 2 and 3 put two probes of
sign $t=\pm1$. All other homes are single and all hands start in
the upper ray $e_4$. Use completed, both-ready load comparisons
with the moving setting. Repeat the question on any wait and keep
both local answers. The listed movements are affordable. Unused
hand results can affect waiting times. They do not change the
completed payments. This is a controlled measurement.

Move the source along either 0→1→5→19 or 0→4→7→17. Move the
probes 2→1 and 3→4, then across 1→5 and 4→7. At each gate sum the
two incoming reserves and subtract both outgoing ones. These
contacts involve a probe and an independently prepared or vacated
single. The probe goes through intact. Changes in load cost are
zero after accounting for the exchange of the carried prices.

A writer of amount $x$ along a gate makes the next crossing
cost $W=(x+t)^2-x^2=1+2tx$. Thus each gate reports $(W-1)/(2t)$.
Match both responses to the same source preparation and reverse
all movements in reverse order. The half-unit debits of the native
comparisons and the exact rational bill calculation agree at
each end. The reversal restores loads, prices and edge readings.
The hands and clocks continue to change.

| Source distribution | Costs for like probes | Costs for opposite probes | Recovered shares for positive source |
| --- | --- | --- | --- |
| Left route | 3, 1 | −1, 1 | 1, 0 |
| Right route | 1, 3 | 1, −1 | 0, 1 |
| Split, with eighth-unit payments | 2, 2 | 0, 0 | ½, ½ |

The last row belongs to a changed price model. In all three rows
the sum of the costs for a given relative sign is identical.
Only the separate receipts resolve the split. Both signs of the
source and both signs of the probes are tested. The two end
readings in a single trial also distinguish fixed halves from
mixing whole routes in equal proportions, as in the
[separate-departure control](SPLIT.md).

### A control in which the split actually occurs

Permit real-valued deviations $q$ from single and real-valued
transfers. Keep the [quadratic bills and equal edge sharing](../SPEC.md)
measured on [a separate contact](PAIR_ENERGY.md). For the first
transfer of half a positive unit from 0 to 1, both deviations
would end at $1/2$. The new edge costs $1/4$ and each end pays
$1/8$ for it. The local load cost is $1/4$ at each end.
After exchanging carried prices the two reserves would have to
be $149/8$ and $157/8$. Neither is payable on the native grid.

Allowing eighths admits both prices. Move the first half on to
19 and take the other half via 4 to 17. The receipt checks each
transfer, both test readings and the entire reversal with exact
fractions. These are alternative work records. They make no
claim about a quantum hand for a fractional load. In particular,
the calculation gives no dynamics for a fractional particle
in the unchanged law.

Ruling out this one direct split would leave open paths through
other real values. The next result covers all finite paths.

## 1 · A finite history with real transfers

At one end let $q$ be the old deviation, $x$ the signed edge
reading using the same incidence sign, and $r$ the deviation
carried with the incoming price. A real gain $f$ changes the
local and edge readings to $q+f$ and $x+f$. The debit in halves
against the incoming price is an integer $n$, possibly negative.
The endpoint rule gives

$$
 n=2[(q+f)^2-r^2]+(x+f)^2-x^2.
$$

The factor of two on the load and the equal sharing of the
edge cost both matter. Rearrangement gives

$$
 3f^2+b f+c=0,\quad
 b=4q+2x,\quad c=2(q^2-r^2)-n .
$$

Allow **either real root**, even when the native load rule would
forbid it. Start with whole deviations and blank or whole edges.
Face writes add signed units. Reserve transfers leave these
readings unchanged. Admit arbitrary finite sums and differences.
The [Lean datatype](RealTransfer.lean) named `Reading` allows
these operations, including histories using unrelated choices
at opposite ends. Every native history has such a derivation.
The larger class imposes no rounding or integer condition on $f$.

**Invariant.** For every resulting number $y$, some odd integer
$d$ makes $dy$ an algebraic integer, meaning a root of a monic
polynomial with integer coefficients. Whole openings have the
property. Sums, differences and products preserve it by taking
a common odd multiple. For the quadratic step take odd $m,l$
so $mb$ and $lc$ are algebraic integers. Then $z=3mlf$ obeys

$$z^2+(mlb)z+3m^2l^2c=0.$$

This equation is monic with algebraic-integer coefficients.
Transitivity of integrality gives the result for $z$. The
multiplier $3ml$ is odd. Induction proves the invariant even
when intermediate transfers are irrational.

If $2y=k$ is an integer and $d=2j+1$, then $y=dy-jk$ is an
algebraic integer. It is rational, hence an integer. In
particular no finite regional sum can be exactly $1/2$ or
$-1/2$. This is an exact exclusion. It gives no lower bound
on the distance from a half for arbitrary unprobed readings.

### Which readings are forced to be whole?

* **A written edge.** Cross it with a calibrated unit that trades
  places with a single. Its edge debit $W$ in work units equals
  either endpoint's debit in halves. Thus $W$ is integral and
  $W-1$ is twice the signed reading in the probe orientation.
  The invariant makes that reading whole.
* **A mobile carrier.** Compare intact passage of the same $q$
  across a blank and an equally oriented unit trail. The two
  isolated costs are $q^2$ and $q^2+2q$. Their difference is
  integral, forcing $q$ whole. The two probes in the table each
  have a blank approach and, on the occupied route, a written gate.
* **Two mobile parts of a unit.** Suppose they can travel intact
  across fresh edges with no other change in load cost. Their
  measured costs $q^2$ and $(1-q)^2$ are integers. Adding one
  to the first and subtracting the second gives $2q$. Both
  parts must be whole. This excludes even unequal positive
  partitions on this domain.

The work-isolation assumption is essential. In the enlarged rule
take opposite deviations $+1,-1$ and a blank edge. Sending
$1/3$ leaves $+2/3,-2/3$ and refunds half to each end, a valid
residual fraction on the original grid. Sending another unit
in the same direction costs $5/3$ on the edge but only one in
total, because the load costs change. The receipt checks these
values and reverses both steps. A unit transfer between fractional
loads alone cannot calibrate the edge meter.

## 2b · From edge responses to a regional reading

For the [contact convention](CUT.md), sum the incident gains
inside a region. Internal transfers cancel and face rewrites
contribute zero. The boundary sum is the change in the regional
reading. This is the argument of
[The neighbours know the charge](../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L348)
and [Gauss continuity](../../../../Lean/EventAlgebra/ObserverProtocol.lean#L181).
The latter states the integer identity. Here the cancellation
also works over the reals. The price proof independently supplies
wholeness for every boundary contact traversed by an intact unit
with isolated work. Add the known opening value to obtain the
regional total. All boundary readings must refer to the same
preparation before the survey writes.

The [exterior circuit](RIM_PHASE.md) tests every boundary contact
of three nested regions. Its phase at 6 reads a signed change
without the monetary values. Moving a sign into the region and
removing its opposite there can give identical final phase
distributions. An opening record decides which total follows.
The [free probe](FREE_PROBE.md) separately tests how the sign of
a source affects motion without scheduling the probe after launch.

**OW-01.** The restriction now follows from endpoint payments
even in a class allowing real-valued transfers. The evidence for
the quadratic rule on native contacts does not independently
force that rule on arbitrary real inputs. Equal cost sharing,
the payment grid and the opening units remain supplied. The
observed sign controls the work and a free movement. The
exterior phase reads the writer's direction even when the probe
sign is reversed. Identifying this unit with the electromagnetic
charge of an electron remains open.

From the repository root, run the price comparisons with
`python -B -m model.candidate_laws.duet.openwave.real_transfer`.
Check the algebraic proof separately from the `Lean` directory
with `lake env lean ../model/candidate_laws/duet/openwave/RealTransfer.lean`.
The proof checks the invariant, regional exclusion and three
wholeness implications. Its hypotheses are the displayed bills
and the finite rules for constructing readings. The Python
comparison checks the application to the two gates.
