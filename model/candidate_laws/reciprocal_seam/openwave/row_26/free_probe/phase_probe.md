# An internal reference on a separately prepared probe

On each of the 80 level-one source sites, prepare a vacancy or a double.
At each distinct body site supply one weak stock entangled in a singlet
with a retained, isolated reference. Keep enrollment and ballots fixed.
The sharp preparation is the single-load arm of the crossed release.
Its C++ records give the local services, their order and the incident
loads. The singlet and final measurements are a replica instrument. The
stock counts alone carry no weak phase information.

Read the probe at the end of the primary release, before terminal service.
Measure each ordered pair of X, Y and Z axes at the probe and reference
on separate replicas. Retain minus, outside and plus at both ends.
Use the native blank restoration on each quiet service. As a sensitivity
control, append a quarter-turn around X, Y or Z according to the probe's
local gateway 0, 1 or 2. Multiply its angle by the incoming peer load
minus one. This comparison preserves every sharp load. Neither the gate
nor the sign reader takes the hidden source address as input.

For each paired preparation record the largest total variation distance
over the nine joint sign measurements. Also compare the ordered words of
(gateway, incoming peer load). If exactly one load changes, record the
two loads as an edge of a graph for that gateway. Tabulate the witnesses
separately for even and odd source addresses on the released enumeration.
This split checks coverage within one sphere. It supplies no independent
physical volume or clock.

Suppose all body sites and both source arms use the same weak unitary
for a given local port number and incoming peer load. This gives nine
gates across the sphere. A single substitution puts the two gates
between identical earlier and later unitaries. Full two-site tomography on the supplied singlet
therefore distinguishes the gates precisely when their channels differ.
If the witness graph is connected for every gateway, equal tomography
on all source arms requires independence from the peer load at each
gateway. Conversely those three load-independent gates produce identical
tomography across source arms with the same enrollment and order. The
test leaves their common motion unconstrained by source differences.

All three pairs of peer loads occur in single substitutions at **each**
gateway in **each** address half. Six paired preparations per half suffice
to test the whole family. Select the first 0-to-1 and 1-to-2 witness for
each gateway from the receipt, then run all nine joint settings on each arm.
The identifiability statement allows noncommuting gates. It assumes
stationary local unitaries, a shared analyzer frame and the supplied
isolated reference. It concerns exact outcome probabilities and unitary
channels up to global phase.

Individual physical gateways can have incomplete coverage. At body 0,
port 1 faces home 3. Across the 79 source placements its two arms see
incoming loads (0, 0) in 78 cases and (0, 2) once. A gate that turns
the weak stock only at that port on load one gives the native joint
probabilities throughout this survey. Testing such a site-specific gate
requires a preparation that presents load one there. Gates with memory
or leakage also require different controls.

In the native law, every original single has a quiet service whenever
enrolled. The verified 49-column write obeys $W^\dagger W=I$, including
on the probe tensored with a reference. The copied sharp-load record is
constant on the weak code. Each of the 6,320 paired preparations therefore
retains the singlet in both arms. Equal analyzer axes give opposite signs
with probability one, different axes give four equiprobable sign pairs,
and every outside outcome has probability zero.

The local quarter-turn comparison changes the readout in **268** pairs.
The largest total variation over the nine settings is one for 175 pairs
and one half for 93. Of the 268, 59 have a first-arrival lag greater than
one in the probe's source journal. The probe alone remains maximally mixed.
These are joint Born distributions on matched replicas. The prepared
reference and its analyzer are part of the apparatus. A proper-time
comparison would also need a freely running clock and a read interval.
[Typed receipt and witness addresses](phase_probe.json)

Run the measurement from the repository root.

```sh
row=model.candidate_laws.reciprocal_seam.openwave.row_26.free_probe
python -B -O -m "$row.phase_probe" --verify
python -B -m unittest "$row.test_phase_probe"
```
