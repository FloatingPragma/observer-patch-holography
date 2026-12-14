# Can the same charged signal be weighed, moved and turned?

**On a prepared ring, an extra lower costs 1/324 of a phase unit above
the ordinary loading price.** A hole costs the same above ordinary
withdrawal. Both are sharp in the static model. The two store clocks
give compatible readings. The signed charge at the ring, the response
to reversed spatial turns and the motion after a local pulse refer to
the same occupied modes.

**This is a candidate for an observer experiment.** Its value depends
on how the charge donors connect to the ring. It measures energy
relative to a specified transfer. The controller, charge transport on
loops and ten internal routes per occupied position are construction
choices. The result gives no identification with the physical electron,
conversion to laboratory units or OpenWave assessment.

| Independent comparison | Reading in the paired layout |
|---|---|
| Two moving inputs at counts one and two | Single offset .00308634 to .00308650 |
| Work at store 18, added lower | 1.67172225 paid, 1.66863583 on ordinary loading |
| Work at store 24, hole | 1.49888275 returned, 1.50196917 on ordinary withdrawal |
| Single addition clock at store 18, odd donors | Simulated 99% interval .0030455 to .0031284 |
| Excess load at the kicked holder after two counts | .43120150 for either charge sign |
| Repeat either lift of a half turn | Reference +1, extra −1, hole −1 |
| Exchange two aligned packets against idle | −1 in the prepared order sector |

The [field calculation](FIELD.md) gives the source, the preparation
rule and the cost of leaving a record of the route. The
[balance](SCALE.md) derives the prediction and both calibrations.
The [frame calculation](SPIN.md) identifies which physical controls
supply the spin and exchange readings. The [Lean identities](Reading.lean)
check scalar steps. The [exact chart calculation](exact.py) uses the
parent law's cyclotomic matrices.

## Which law runs?

The [v4 release](../../SPEC.md) enrolls trees and uses disjoint contacts.
The [passive path](../filled_arms/PASSIVE.md) holds contacts active
together. Its narrowest signal on one sublattice misses the inferred
bulk edge by at least .40655 in root mean square on ten holders.
The ring closes the path and holds the contacts active. Closing a
charged path by bare swaps leaves a record of winding. The ring uses
an additional circulation-preserving transfer on its cycles.

The apparatus keeps fourteen copies of the same cables, one mobile
lower per copy. Each occupied address has ten equal-charge route
settings. The added route comparison uses the [v4 chart words](../../CHARTS.md)
and one reference sign. The copies interact through the preparation
and detectors. During release their generators add. The store
contacts stay closed. The occupied spin code costs the same in
the store and on the ring.

For a tree the field transfer agrees exactly with the v4 current.
For a common spectator route, one active edge on one copy acts on
positions as the v4 single-lower edge up to a common phase. The
original bookings and release remain independent controls. The
ring does not establish that the registered rules generate the
controller, that the extended stock preserves the full five-level
service in every experiment, or that the other OPH predictions hold
on this extension.

## Replay

From the repository root with the [model dependencies](../../../../requirements.txt)
installed, print the records and run the checks. The output includes
both donor orientations, every simulated clock count and both transfer
directions. The experiment is a finite calculation on declared cables.
It uses no archived launch or cosmic time.

    m=model.candidate_laws.reciprocal_seam_v4.research.charged_ring
    python -B -W error -m "$m"
    python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m"
    lean -DwarningAsError=true model/candidate_laws/reciprocal_seam_v4/research/charged_ring/Reading.lean
