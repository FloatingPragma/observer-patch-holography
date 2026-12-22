# What can a Tally observer infer from one impact?

The calculation applies to Unison Tally on either hand.
The final law remains open. This is a finite instrument
theorem. The edge service, the echo clocks, the collision
rule and the two counters are parts of the construction.

## 1 · Substrate

Each new packet carries two nonempty lists of lengths
\(a,b\). Call the side addressed by the instrument the
first list. One period consumes a traversal of both lists,
one adjacent message per entry. One list makes the charge
advance and the other makes it retrace its steps. Use the
signed direction of the addressed list. Define

\[
 E=a+b,\qquad P=a-b,\qquad C=ab.
\]

The [instrument](material.py) offers \(f>0\) entries to the
first list. It keeps the old comparison cells in their order,
laying them out again in rows of width \(a+f\). If the last
row is short, it refuses the entire offer. Otherwise it needs
\(C/(a+f)\) rows. The excess \(g=b-C/(a+f)\) of the second
list leaves at the opposite port. This is positive because
the width increased. Each actual receipt obeys

\[
 (a+f)(b-g)=ab,\quad
 W=f-g,\quad I=f+g,\quad E'=E+W,\quad P'=P+I.
\]

Use \(f=g=0\) on refusal. The words **work** and **impulse**
refer to these two measured ticket balances. Only the first
counts the change of inventory. The second counts the signed
change between directions. The positive charge stays with the
receiver when the apparatus sends the two lists to counters.
No assumption about the cost of the mesh enters this accounting.

Thus \(M^2=E^2-P^2=4C\) is invariant by construction. The
positive root is the total count at rest whenever rest exists.
The complete set of admissible states at fixed \(C\) consists
of the ordered factor pairs. Any two different pairs are
connected by an offer on the side that increases, of size
exactly that increase. This statement concerns the possible
instrument settings. The experiment uses only two specified
offers. In particular

- A rest setting exists exactly when \(C\) is square.
- For \(C=1\) there is no accepted positive offer. For prime
  \(C\) the only possible change is reversal at zero work.
- Two accepted offers in succession on the same side require
  at least three factor pairs. An unmeasured weight on this
  instrument can simply mean a lack of accessible transitions.

## 2a · Observer measurements and effective quantum fields

On the following paths the echo range \(D\) between successive
blinks equals the absolute directed displacement \(|P|\).
The measured elapsed count is \(T=E\), in units of one adjacent
transmission. The clock comparison below
specifies the domain. A shorter return can spoil the inversion.

### One impact and two speed magnitudes

Give the [reader](scale.py) only \(f,g\) and the two unsigned
ratios \(v=D/T,\ v'=D'/T'\). For an accepted impact test
each possible signed initial velocity \(u=\pm v\). Expansion
of the conserved product gives

\[
 W E-I P=(I^2-W^2)/2=2fg,\qquad
 E=\frac{2fg}{W-Iu},\qquad P=uE .
\]

Require a positive denominator and
\(|P+I|=v'(E+W)\) with \(E+W>0\). There is at most one
solution. If \(W\ne0\), the two speeds fix the two ratios of
energy to the common positive rest reading as
\(1/\sqrt{1-v^2}\) and \(1/\sqrt{1-v'^2}\). Their difference
times the rest reading must equal \(W\). Once \(E\) is known
the linear equation fixes \(P\). If \(W=0\), the nonzero
impulse and equal absolute momenta require \(P=-I/2\).
A nonzero initial speed then fixes \(E\). Zero initial speed
is incompatible with that reflection.

Carry the predicted pair through any subsequent measured
work and impulse. The two withheld exit counts, in either
order, must be \((E_{\rm end}\pm P_{\rm end})/2\). This is
a prediction across instruments on a completed delivery.
It does not require the impact reader to know the birth
counts, orientation, absolute period or time of creation.

As a competing account, take constant positive Newtonian
mass, momentum \(m u\) and kinetic cost \(m u^2/2\) in the
same units. The measured impulse fixes \(m=I/(u'-u)\).
A solution exists exactly when some assignment of the two
signs gives \(u'>u\) and \(2W=I(u'+u)\). Reflection alone
cannot distinguish the accounts. This comparison tests that
specific kinetic response. A different detector model can
make the same observations.

### Two impacts without any speed measurement

From the first receipt and the cumulative receipt form
two equations \(WE-IP=(I^2-W^2)/2\). A nonzero determinant
gives both incoming counts. Independently, at the end of
offer \(j\), let \(F_j,G_j\) be cumulative accepted offers
and refunds. Expanding one retiling gives

\[
 -g_j a+f_j b=g_j F_j+f_j G_{j-1}.
\]

The [two calculations](impact.py) must agree. Neither
uses the clock, range or exit counters. The two columns
can still have rank below two. We report no reading from
this pair of equations then. Reconstructing the event
association itself takes the clocked arrivals.

### Work and range without measured cycle durations

For the first change with \(W\ne0\), subtracting
\(E^2-D^2=(E+W)^2-D'^2\) gives

\[
 E=\frac{D'^2-D^2-W^2}{2W}.
\]

Add or subtract the recorded work to predict all three
periods. The clock test scores the first such comparison
even when it fails. The numerator uses the measured range.
Replacing that range with the difference of the exit counts
would remove the test.

## 2b · Emergent consensus universe

Each home sends two repeating adjacent probes, launching
the second one opportunity after the first. Each returns
after two transmissions. Together they advance the
display once per transmission after the initial wait.
The difference of the first two marks measures one unit
in the local display. On the first return each home also
emits its own challenge. A newly reached home sends an
answer back along its first predecessor chain. At each
distance the earliest arrivals extend the previous front
by exactly one edge. Induction therefore gives the
shortest directed hop count on this undirected graph.
The answer retraces those edges with equal service.

Half the difference between the return and launch marks
in local units gives the range. Subtract the range from
the one way challenge of home 0 to align a local display
with its launch. This assumes reciprocal propagation
and the stated service. The [reader](observe.py) checks
reciprocity. Independent positive affine changes to all
displays and permutations of the storage rows leave the
comparisons unchanged. These operations cannot test a
real change in the propagation rule.

Along the alternating route the two legs of a cycle
cancel on retracing. Its signed displacement is \(P\)
on the unfolded route. The endpoint range is **at most**
\(|P|\). When equal, the observers recover the finite
proper interval between those corresponding phases,

\[
 \Delta\tau=\sqrt{T^2-D^2}=2\sqrt{C}.
\]

A stopped cycle of the same packet then gives the same
period directly on one local clock. At rest the two legs
still move. A coincidence of endpoints after winding
around a loop would give no such calibration. For
consecutive cycles use the sum of the separately measured
intervals. A single range between distant endpoints can
take a shortcut, even when each individual comparison works.

### Why these packets cannot establish an electron

There is a direct obstruction to using this trajectory
as a charged test body. In the [parent comparison](../unison_loom/law.py)
the same electric offset enters both offers. It cancels
from the winner in exact arithmetic. Given the same
initialization and comparator noises, a change to that
offset leaves every contact word unchanged by induction.
The hand never votes. The lists depend only on these
words. Every flight and refund depends only on the lists,
local itinerary and supplied offers. The routing graph
and echo service are fixed. Thus even a changed electric
field can give exactly the same motion and clock readings
of this packet. The field can record charge motion without
accelerating that charge. Numerical rounding in the
comparison supplies no physical interaction.

Exchanging the names of two concurrent packets also leaves
all readings unchanged. Their independent contributions
add, with no phase sensitive exchange channel or exclusion
at a common detector. The detector cannot test fermion
statistics. The rule supplies no spin measurement, universal
proper clock, independent scale in physical units or
gravitational response. This obstruction concerns the
specified carriers. A different collective observable
would need its own preparation and tests.
