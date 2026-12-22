# Can two receivers track a charge with the transfer words hidden?

**Yes, on a specified part of the delivered record.** Home 0 and
the last home compare which detectors fired and which of two opening
readings was larger. In [Unison Arc](round_screen/spectra/identification/CHARGE_IDENTITY.md)
this determines a complete charge map by the eighth write on each of
the twelve spheres at levels 2 to 4. In [Loom and Spindle](../../candidate_laws/unison_spindle/CHARGE_IDENTITY.md)
five opening writes suffice on all eight matched pairs. The receivers
can also forecast the next map. An unidentified tag carried by a charge
can have several possible origins even with every transfer in view.
Spindle is the reference law. Loom is its control.
The final law has not been found.

[Reader](charge_paths.py) · [Local implications in Lean](ChargePaths.lean)
· [Contact order](charge_modes.py) · [Independent enumeration](../../candidate_laws/unison_spindle/test_charge_identity.py)

## 1 · What is hidden

The two receivers authenticate their deliveries first. Their common
records supply the partners and order of each home's three contacts.
Use an active write as a group of comparisons in this order. A write
has no assigned duration. Hide the starting loads, individual transfer
words, final loads and the plus or minus readings of the hands. A firing
is visible even when the outcome is hidden. The only other requests
ask whether the lower address reports the larger opening at one contact.
The release reader uses the complete journal for custody. The inference
receives the contact order, firing masks and requested comparisons.
The exhaustive search also uses the announced stopping point.

Write the local load as \(a\in\{0,1,2\}\) and call \(q=a-1\) the
signed charge in units of one transfer. At a contact with loads a and
b the lower address takes \(\lfloor(a+b+w)/2\rfloor\) and its partner
takes the remainder. Here w is 1 on a lower-address win and 0 otherwise.
An endpoint fires once at the close precisely when its load changed
in at least one of the three contacts. A return to the opening value
can fire. Complementing the loads by \(a\mapsto2-a\) and reversing
every comparison preserves the firing masks and settlement. Firings
alone cannot fix this sign convention.

## 2a · Recover the map and its ambiguities

There are 41 possible four-entry local paths with changes at most one.
A silent home allows three constant paths. A firing allows the other
38. Across a contact retain a path only if some path of its partner
has the two required outputs. Across writes require equality at the
join. Repeat until no domain shrinks. Every full consistent history
survives each removal since its own opposite path supplies the required
support. A single surviving closing value is therefore forced on an
authenticated delivery. Multiple local values can require a further
joint check. The Spindle calculation branches on the remaining domains
and checks every resulting history against the first settlement.

For a sequential reading request all comparisons for successive writes
until every closing value is determined. Stop looking for this first
map after twelve writes or at settlement. For each later write, a
contact with a silent end cannot move charge. Equal loads hold and
opposite charges disappear together. At an odd total, if either active
end needs its first change and has no later active partner, exchange is
forced. Otherwise ask for the comparison. The first map and each
subsequent change use only reports through that close. The receivers
check every inferred map and transfer against the withheld words.
This procedure gives a sufficient number of requests. It need not
minimize them.

An exchange with a single continues a signed track. Opposite charges
terminate both tracks. At a contact between equal charges, start two
fresh segments. To ask where an invisible tag could have started, give
both outgoing ends the union of possible origins. This is exact for
one tag free to stay or cross at such a meeting. Every possible incoming
tag can reach either end and neither choice changes a reported load.
This argument gives marginal possibilities for each end separately.
A detector that follows a distinct internal mark would pose a different
question.

## 2a · Predict the next signed map

For every known map with continuation announced, seal the next firing
mask, comparisons and closing values. Include the last active write.
Let \(A_e\) average the two entries of contact e and leave all others
fixed. Apply these projections to the signed opening in partner order,
giving \(m=Rq\). Disjoint comparisons commute. The two opening errors
are independent and identically distributed. Their difference cancels
the common field. At an odd total each sign has probability one half
given the earlier comparisons. At an even total the mean is exact.
Iterating conditional expectations gives the forecast m. It can spread
charge across several possible addresses.

For each rival z use the present map, its uniform average or the
projection product in reverse order. Add up the squared separation D
and the saving S in squared error on the actual next reading y,

\[
 d=m-z,\qquad D=\sum\|d\|^2,\qquad
 S=\sum(\|y-z\|^2-\|y-m\|^2).
\]

Here is a finite check on the size of the discrepancy. A contact adds
zero or a fair signed half times the endpoint difference vector to its
projection. Later projections carry that error to the close. Propagate
d backwards through those later projections to get b. The contact's
contribution to \(S-D\) is zero or a fair signed \(b_i-b_j\).
Its conditional exponential moment at \(\lambda\) is at most
\(\exp(\lambda^2(b_i-b_j)^2/2)\). The squared norm lost on averaging
b is \((b_i-b_j)^2/2\). Telescoping in reverse bounds the sum of
these losses by \(\|d\|^2\).

Thus \(\exp(\pm\lambda(S-D)-\lambda^2 D)\) is a nonnegative
supermartingale at successive closes, starting at one. With
\(\lambda=1/2\), the probability of ever violating

\[
 |S-D| \le D/2+2\log(2\cdot28\cdot3/0.05)
\]

is at most 5% across both tails, 20 Arc and eight matched histories,
and the three comparisons. This union bound needs no independence
between histories. It applies to the fixed readers under the stated
noise law, including a data-dependent first complete map and stop.
The archives were inspected. The check is retrospective. The reversed
product is a rival forecast on the same reports. Reordering disjoint
contacts alone gives exactly the original forecast.

## 2b · Can the field accelerate this track?

In [Arc](candidate.py) and [Loom](../../candidate_laws/unison_loom/law.py), including
[Spindle's change of hand](../../candidate_laws/unison_spindle/law.py), the two openings
share the same directed field value. Fix the partner order, initial loads
and the difference of the two detector errors at each contact. Adding
any common field shift to both readings leaves their ordering unchanged.
Induction over the comparisons preserves every transfer, every firing
and the stop. This is an exact statement for real arithmetic with
distinct readings. The [Lean proof](ChargePaths.lean) treats an arbitrary
sequence of comparisons with integer reports, which also covers rational
inputs expressed with a common denominator. The archived Arc pulse
checks the finite implementation on matched preparations.
A differential shift exceeding the margin in
the opposite direction can reverse an odd choice.

This particular drive has zero sensitivity to inertia through the
charge track. Inferring a mass from acceleration would require a
calibrated change in the odds of motion or another force observable,
and independent distance and clock readings. A field response to a
transfer tests the opposite direction of influence.
