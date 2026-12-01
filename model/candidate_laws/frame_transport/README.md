# Frame transport

Frame transport is an experimental candidate. It applies Interval Echo's seam law to three species of load on the same ports: the registered load of Interval Echo and two framed loads of port loads +2 and −3, which take a transport phase on the seams of every cell. The registered loads of the cell give that phase: one unit at a port turns a unit port load by one twelfth of a turn around the port. Interval Echo's repair rows hold on the registered load, the five code levels sit on the two framed loads, and no single excitation carries both. [Specification](SPEC.md) · [Law receipt](results.json) · [Gateway comparison](gateway_channel.json) · [Scorecard](SCORECARD.md)

## What holds

**The registered load is Interval Echo.** The registered loads set the link phase of the framed loads, and no other term couples two species. The registered load is the same with or without a framed load. On one cell and on 20, 80 and 320 cells the one-load generator of the registered load equals Interval Echo's with difference 0, its seam is the registered seam, and a framed seam with empty ports and a blank memory contributes no term. Interval Echo's rows on the seam write, the Gram band, the records, the projection, the consensus service, the strict wedge and the public events therefore hold on the registered load.

**The framed loads carry five levels.** One load of port load +2 has three states of least seam cost, at 0.690983. One load of port load −3 has two, at 1.185672. On these five levels twelve port turns are independent and closed: rank 12, closure 12, traceless, a trace form between 0.1 and 2.5 and all 66 brackets inside their span. Each of the sixty rotations of the cell carries the turn of port p to the turn of port r(p). The central words that act as the identity form one cyclic group of order six, and the weak full turn is at distance 2 from the identity.

**The registered loads turn the frames.** A cell with one unit of the registered load at every port gives a unit port load one whole turn round the cell, which is the registered link table and the fluxes 2 and 7 of the two framed loads. The frames are single-valued only for totals that are multiples of twelve. Of the 73,789 placements of twelve units with loads 0, 1 and 2, the three levels of the +2 load exist on the settled placement alone, and the two levels of the −3 load on the 141 placements that are equal on opposite ports. One unit at a port acts on the levels as the turn of that port, with the weights 0.260742 and 0.184658 on the three levels and 0.044721 on the two levels. The registered seam event returns every one of 200 uneven starts to one unit per port; before its last write the port turns have at most 7 directions, and on the settled cell they have 12 that close.

**A moved unit is a weak port service.** One unit of the registered load is taken to another port, held and taken back. The framed load is then outside its least-cost level with probability at most 0.014875 (+2) and 0.015692 (−3), and its port record changes by up to 0.646668 and 0.387549. The 132 moves give eight directions on the three levels and three on the two levels, eleven that close. Exchanging the order of two moves changes the port record by 0.373809 and 0.12517 on average, and the same move twice in either order changes nothing. Histories of twelve to fifteen moves perform the rotations of the cell by 72, 120 and 180 degrees: a framed load prepared at port s is read as one prepared at port r(s), with port records within 0.038397 (+2) and 0.080124 (−3) for all twelve ports.

**A gateway serves whole contents.** The declared service of a gateway writes one framed load when the counts of its two observers differ by two or more, and exchanges their whole contents on one fair bit. On 20, 80 and 320 cells the totals of each species are kept, the squared counts fall by exactly the sum over the writes, and repair ends with counts that differ by at most one. Three random orders of service give the same shared records as the rounds. With port readings the shared records equal those of the counts and the reading probabilities sum to one, so the loads stay in the code levels. Closed paths of gateway crossings realize all sixty rotations of the cell, with charts taken from the incidence of the gateway ports. In the completed histories of 320 observers, the port records of a +2 load one event apart are correlated in the band 3 of port deviations, 0.020809 per direction against 0.004362 in the band 5 and 0.000229 in the band 3', and those of a −3 load in the band 3', 0.013825 against 0.000428 and 0.000018. Around the corners of the federation run loops of five or six observers. On 320 cells 78 of the 162 loops have a nonidentity product of the gateway charts: 16 by a half turn, 18 by a third of a turn and 44 by a fifth or two fifths of a turn. [Service](gateways.py)

**The class of a content is recorded on its gateways.** The class of a content is three times the number of its −3 loads minus twice the number of its +2 loads, modulo 6, which is six times its hypercharge. The class that one service carries from the first end of a gateway to the second is a function of the shared record of that service, and the register of a gateway is the sum of these classes over its services. At every end of every service on 20, 80 and 320 cells, for three seeds, the class of an observer's content equals its class at the start plus the signed sum of the registers of its three gateways. For the ball within one to four gateways of every observer, the class inside equals the signed sum of the registers on its boundary. This is the [face register of the particle paper](../../../paper/tex_fragments/DEFECT_PARTICLE_CLASSES.tex) read on the federation, with the observers as faces and the gateways as seams. Every write changes the classes of its two observers by a conjugate pair, in 21 channels, and 10 writes of these runs make a conjugate pair from two contents of class zero. [Class register](gateways.py)

**A prepared content persists and travels.** One content with one load of each framed species, prepared at one observer of an empty federation, is held whole by exactly one observer in each of 60 rounds on 20, 80 and 320 cells, and is found by other observers with its two counts intact. A content with two +2 loads is taken apart by the write in the first round.

**Local port records show three directions for every species.** The [registered spatial reader](../../evaluation/patch_spatial_readout.py) receives relabelled arrival probabilities of one sharp load on one cell. For the registered load and for both framed loads the slowest nonconstant response has multiplicity three, four times its projector is the Gram matrix of the port directions, twice and three times the exposure give the same subspace, and the best two-component Gram has relative error 0.57735. The registered equal-hop inverse returns on the registered load. The table of a framed load differs from the registered one by 1.73 × 10⁻⁵ (+2) and 3.29 × 10⁻⁵ (−3). An inverse with one flux through every inferred triangle fits 2 and 3 twentieths of a turn and predicts the 288 held probabilities of each species within 10⁻¹⁰. [Witness](witness.py)

**Three components reach the neighbouring observers for every species.** The [registered neighbour readout](../../experiments/interval_echo_space/README.md) runs unchanged on one sharp load of each species under the seam law, with its sender sites on 20, 80 and 320 cells, its relabellings, its exposures 2 and 4, its gates and its trial counts. On the registered load it reproduces the registered result. On each framed load three components are inferred at all nine sender sites, all nine exact gates pass at both exposures, and all 72 held words are decoded from finite counts. At exposure 2 the smallest singular value of the neighbours' joint response is 0.250252 to 0.491434 of the largest for the +2 load and 0.263249 to 0.534569 for the −3 load, and no single neighbour resolves all three components. [Witness](witness.py)

**The contents carry the labels of one generation.** The twelve blocks of fillings of the five levels are multiplets of the colour and weak parts of the turns, with the hypercharges of the quark and lepton fields of one generation and their conjugates. Every write of a gateway keeps the class sum modulo six. All 17 particle identifications are open. [Particle search](particle_search/README.md)

**Observers record the central words.** On a load shared by two cells of the 20-cell federation, 30 of the 36 central words change later port readings and the six identity words change none. A weak full turn in one of the two cells changes the readings of a −3 load by 0.278011 in total variation and leaves a +2 load unchanged.

**Every species has the seam law.** For each species the write is a complete Kraus family on all sixty directed seams of the cell. It keeps the total load, balances its outputs with a fair tie bit and respects endpoint exchange. Written labels are orthogonal projectors on the input contrast. Adaptive echo-and-read branches keep the marginal of a disjoint reference, and every generator is Hermitian.

## What does not hold

- A framed load holds at most one unit on a port and has no input of contrast two. The strict write, the consensus service and the projection rails act on the registered load only.
- The band witness fails on each framed load. Fair address writes relax the port at which observers find it by −L/2, as for the registered load. No map intertwines its response with L/2 on the slow band.
- The registered load does not answer the port turns. Through the link phase it applies eleven of the twelve directions; the twelfth, the common circle, is a number on each framed species. Interval Echo's current instrument is outside its domain on a framed load, whose antipodal source reaches levels of 3, 5 and 4 states (+2) or 2, 6 and 4 states (−3).
- A unit of the registered load is taken to another port and held there by the observer. A settled cell moves no unit by itself. The histories that turn the cell come from a numerical search, and the −3 load is outside its least-cost level with probability up to 0.099756 after them.
- A framed load is defined on a cell whose registered loads total a multiple of twelve. Interval Echo's own preparations hold fewer loads, so no witness joins a framed load with a registered excitation, and none moves a unit of the registered load between cells that hold a framed load.
- The port turns are a declared service that applies exact exponentials. A bare port phase at strength 0.05, applied for a turn angle of 1, leaves the least-cost level with probability up to 0.001225 (+2) and 0.004277 (−3). Bare addressed port phases with the flow of the cell give one load 143 visible directions.
- At agreement energy 8, 8 of the 11 fillings of one cell have the number of states of the exterior algebra of the five levels, and 5 also obey the brackets of the twelve turns. The lowest levels of two and three loads are read on one seam or one face with probability above 0.98. Three +2 loads have one lowest state only up to an agreement energy of 1.2309.
- The seam between two cells passes one direction of three (+2) and one of two (−3). A load settled in one cell is read outside the least-cost levels of every cell with probability up to 0.051 (+2) and 0.187 (−3) after 1, 5 and 20 time units.
- The service of a gateway is declared for the framed contents. The exchange of whole contents through the one seam of a gateway is a word of twelve visits that is not compiled, so the service is no event of the seam law, and the reading of ports follows a supplied rule. Two contents that meet change places and do not combine.
- No loop of the cell acts as an element of order three. No reflection of the cell preserves the generator of a framed load, which is a handedness of the cell levels. Spacetime spin, chirality, a family band on the framed loads, overlap transport and refinement have no evidence here.
- The band of three states of least cost, which the gauge paper proposes as the carrier of the families, belongs to the registered load. A deviation of the registered load in that band acts on the three levels as three of the eight colour directions, with weight 0.260742, so the band is no gauge-neutral family factor here.
- The register of a gateway records the classes that crossed it and acts on no content. The product of charts around a loop relabels the return distribution. Each gateway also samples a port, and the class register adds no phase. The rotations around the loops are fixed by the incidence of the gateway ports. No write ends in two contents of class zero, two contents never fuse, and the sum of all classes is that of the start, which is not zero for a random filling.
- Interval Echo's rest-energy and inertia counterexample applies on the registered load.

The scorecard grades the axiom and finite-theorem rows, lists that counterexample under the joint requirements, and grades the observer rows on persistence, propagation, the three local directions, their arrival at neighbouring observers and, in part, the three directions of a field measured by observers. The other rows carry no assessment for this candidate. On the registered load Interval Echo's assessments of those rows, with their counterexamples, apply through the identity above.

## The common checks

The one-excitation sector has 36 registers, twelve ports for each species, and each register key ends with its species index. The common carrier checks pass on it. Two facts qualify that result.

- Two half-turns about perpendicular axes commute up to +1 on the registered load and on the +2 load, and up to −1 on the −3 load. Compared across all 36 registers the product phases of two rotations differ by 2. The harness compares them within each species, where one common phase enters no record.
- The multiplicity check passes because the three-state level of the +2 load, at 0.690983, is the first level above the lowest of the whole sector. The slow triplet of the registered load lies at 1.381966. On its own sector each framed load fails the check, with five and six states in the first level above its lowest. With no agreement energy on the framed loads the whole sector fails it, with two states at 0.494689, and all 11 fillings have the states of the exterior algebra. The registered candidate keeps Interval Echo's agreement energy on every species.

## Specified by hand

- every setting of Interval Echo, on the registered load
- the port loads +2 and −3, chosen so that twelve port turns are independent and closed on the least-cost levels; they are not derived
- one twelfth of a turn of a unit port load around one unit of the registered load, the opposite sign of an odd port load, and no link phase on a seam between two cells
- exclusion on the framed loads, the sign −1 of a filled seam, the same sign in the written reversal and the seven-state memory; the relative sign of the two framed loads is unspecified
- one seam memory for each species
- the agreement energy 8 on the framed loads
- the port turn service and its word schedules of 512 and 2048 steps
- the service of a gateway: its write, its fair bit, the order of service by colours, the reading rule and the least position of the gateway ports
- one phase reference at each port: a rotation of the cell acts with compensating port phases
- no reading that compares a +2 load with a −3 load

The link phase on a seam between two cells is a free setting, set to zero. The readings on the 20-cell federation were computed at that value only, and no witness isolates the phase around a loop of cells.

## What survives a gateway reading

On a gateway that splits two −3 loads, two observers obtain zero equal-port readings in their common chart. Two local readers applied to a fixed separable preparation give at least 1/18. A classical service that passes the first port label to the second observer before their reading reproduces the full four-port distribution. When the observers read the two resulting port states again, the coincidence probability is 2/27. On a transported content with one load of each kind, recording both ports limits the best possible reference fidelity to 1/6. Keeping the counts intact and carrying an unknown quantum state are distinguishable with the endpoint port reader. A comparison law computes the maximum fidelity at each reduced strength of the port reading. [Derivations and assumptions](SPEC.md#what-the-two-port-records-determine) · [Gateway results](gateway_channel.json)

## Registered transfers between cells

The registered seam can move one unit between two legally framed cells and leave neither with a consistent link field. Only three of 5,445,111,681 legal two-cell placements survive every selectable registered write. A boundary counter and an equal redistribution both extend the field, and predict different sharp port readings on the same recorded transfer. In the counter law a closed circuit also leaves an observable phase after the raw loads return. These tests concern the constituent seam and use the registered law's coefficients. [Construction and proof](SPEC.md#registered-transfers-between-framed-cells) · [Crossing and readouts](flux_audit.json)

## Replay

```sh
python -m model run --law frame_transport
python -m model evaluate --law frame_transport
python -m pytest -q model/candidate_laws/frame_transport
python -m model.candidate_laws.frame_transport.particle_search.study --check
python -B -O -W error -m model.candidate_laws.frame_transport.gateway_channel
python -B -O -W error -m model.candidate_laws.frame_transport.flux_audit
```

The first command recomputes the receipt and compares it with the stored file. [OpenWave status](openwave/README.md)
