# A local phase reveals a change hidden from every unprobed pair

**2a · Observer measurement.** D changes the phase along a single colour ray
just before release. H reads that same ray after its second continuing
record. Across the two preparations at \(t=\pm1/8\), H's pass probability
increases by \(111/250880\) even though all 36 pair marginals agree
between the unpulsed trials at every stop. The two end triples give a
larger response and an independent prediction for their sector entropies.

This is a simulated follow-up to the [nine-holder preparation](../row_26/nested_screen.py).
Its [registration and readings](../row_26/nested_screen.json) identify A through I
on Level 202, run `level202-r3000`, release `20261203-electric-seams-v1`,
manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
The supplied singlet preparation is \((f(F)+tY)/42\), with
\(Y=(F+F^\dagger)/2-73I/672\) on the singlet and \(F\) the sweep
starting just before DG. Each holder counts continuing records including
waits. The matched visits are DG, GH, GI with BC, CD with BF, DE with AB.

## One pulse setting and one binary read

Use fresh copies and the same agreed ray \(P\) at sender and receiver.
The sender applies \(I-2P\), preserving the incoming correlations.
Six [booked](../../charts.py) \(\pi/6\) pulses on one port give this
flip on the three colour levels. Allow those bookings in preparation.
The terminal pass test and alignment are supplied. Keep all trials.
A fresh replacement colour would discard the sender's correlations,
leaving an unchanged pair on each path. With the pulse omitted every
local pass is \(1/3\).

| Path | Receiver record | Pass at zero drive | Pass slope per unit \(t\) |
| --- | ---: | ---: | ---: |
| D → G → H | 2 | 0.32251909584 | \(111/62720\) |
| H → G → I | 3 | \(1/3\) | \(-449/62720\) |
| F → B → A | 5 | \(1/3\) | \(-701/62720\) |

Apply each pulse at launch. H and F can defer theirs to just before
their first turn since their earlier visits are waits. Disjoint turns
after the last useful contact leave the local pass unchanged.
Record 2 is earliest for a single local operation at release with one
remote single-site read and no correlated auxiliary. At record 1 that
read depends on at most an unchanged input pair. Absolute errors below
\(111/501760\) per full-flip pass probability preserve all three contrast
signs. The [receipt](singlet_tag.json) reports exact-model predictions,
without a claim about achieved sampling precision.

## Inverting the comparison

Order the three sites along the path just before its first useful turn.
Write \(X=S_{12},Y_2=S_{23},Z_2=S_{13}\) for swaps,
\(\Sigma=\langle X+Y_2+Z_2\rangle\) and \(c=\Re\langle XY_2\rangle\).
For **any** unpulsed triple invariant under common colour rotations, the
full-flip pass probability is

\[
 r=\frac{11}{30}-\frac{\Sigma}{20}+\frac{3c}{20}
   =\frac7{24}+\frac3{40}p_++\frac38p_-,
 \qquad p_\pm=\frac{1\pm\Sigma+2c}{6}.
\]

Here \(p_+,p_-\) are the symmetric and antisymmetric weights. To verify,
rotate the chosen ray to the first basis vector. Set
\(U=(I+iY_2)(I+iX)/2\) up to phase and \(V=I-2P_1\).
The traces of \(V^\dagger U^\dagger P_3 U V\) against
\(I,X,Y_2,Z_2,XY_2,Y_2X\) are \(9,3,3,3,2,2\).
These six permutations span the invariant inputs, so matching these
traces suffices. The pulse can leave the singlet. The [tests](test_singlet_tag.py)
also propagate all 1,680 balanced words through the actual contacts.

Even one booking suffices on the displayed family. For a phase
\(e^{i\theta P_1}\), expand the two pulse factors and take the same six traces.
The excess over \(1/3\) is
\[
 \sin^2(\theta/2)(r-1/3)+\sin\theta\,
 \left\langle I/12-(X+Z_2)/8+i(XY_2-Y_2X)/16\right\rangle .
\]
The last expectation has zero slope on all three paths. A single
\(\pi/6\) pulse retains \((2-\sqrt3)/4\) of the full slope.
For general invariant inputs averaging opposite phases cancels the odd term.
Eleven positive bookings realize the opposite phase on colour.

On unpulsed copies, query one uniformly chosen pair in a common basis.
Its pooled equality probability \(m\) gives \(\Sigma=12m-3\) by the
two-site symmetric projection. These two binary frequencies recover
both sector weights. Keeping both mixed multiplicity labels, the
edge contribution in nats is
\(Z=p_+\log 10+(1-p_+-p_-)\log 8\). Hence for finite changes
\[
 \Delta Z=\frac{\log10}{6}\Delta\Sigma+
 \frac{\log(5/32)}9(20\Delta r+\Delta\Sigma).
\]
At \(I/27\) the full entropy derivative vanishes, so the complementary
logical entropy slope is \(-Z'\). On GHI and BFA the pair sum is fixed.
The remote pass alone predicts \(Z'=0.029530817661,0.046104906861\)
respectively. A held check on those same arms gives
\(\Delta r=\tfrac32\Delta\Pr(\text{three equal})
=-\tfrac3{10}\Delta\Pr(\text{price switch})\).

**2b · Shared scope.** The observers can compare the ordered contacts and
the sector changes. These probabilities do not calibrate proper intervals,
physical boundary areas or a gravitational coupling. A change in pass rate
at a fixed visit does not establish a change in travel time.

From the repository root run
`python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.singlet_tag`.
