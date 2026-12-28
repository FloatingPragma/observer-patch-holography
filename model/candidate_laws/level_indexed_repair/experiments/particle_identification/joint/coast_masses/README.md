# Can four coast measurements distinguish two masses without tagging the outgoing particles?

**Yes, for an isolated, elastic, collinear encounter of two freely moving massive bodies.** A change in their *unordered* pair of velocities then proves that their masses differ. The same readings determine the mass ratio. On prepared Level 202, observer 2035 has records of an actual two-input meeting. In another experiment it receives timed replies from the same neighbour. Selected intervals on that fixed link pass even the fourth-coast prediction and give an apparent mass ratio of √(5/2). This control shows why the clock must follow each freely coasting body through the encounter. [Meeting records](../../matter/exchange/README.md) · [Clock records](../frequency/README.md)

## The comparison on one collision

Use one inertial frame and a common positive direction. On each coast, measure two separated radar transmissions and their matched returns on the caller's calibrated clock. Write their interval ratio as \(D^2=\Delta t_{\rm return}/\Delta t_{\rm send}\), with the caller looking in the positive direction. For a collinear body \(D=e^\eta\), where \(\eta\) is its signed rapidity. Looking the other way reverses the sign of \(\eta\). A constant turnaround delay on one coast cancels. Establish that each pair follows the same body on that coast, that both coasts on either side belong to one event, and that the radar tracks are effectively longitudinal. Include any recoil, heat, internal excitation or missing radiation when testing isolation and elastic scattering. [Radar calibration](../../../../openwave/recoil_comparison/radar_mass/README.md)

Call the incoming stretches \(a>b>0\) and the outgoing stretches \(d>c>0\). In units with \(c_{\rm light}=1\), a mass \(m\) has \(E+p=mD\) and \(E-p=m/D\). For equal masses the sum of the two stretches and the sum of their reciprocals are both conserved. Together these determine the product, hence the unordered pair. An unchanged pair permits any mass ratio if both bodies continue straight through.

If the pair changes, the initially faster body must leave on the slower coast. To see this, let its mass be \(m\) and the other mass \(n\). For the assignment \(a\to c,\ b\to d\), the two conservation laws give \(m(a-c)=n(d-b)\) and either no change or \(ac=bd\). The other assignment would require \(ad=bc\) in a changed event, impossible under the measured ordering. Thus three coasts give a held prediction for the fourth, and the masses of the **incoming** tracks obey

\[
 d=ac/b,\qquad m/n=(d-b)/(a-c).
\]

The quotient must be positive and finite. A common boost rescales all four stretches and cancels. As a design example, \((a,b,c)=(2,1,3/2)\) predicts \(d=3\) and \(m/n=4\). With simultaneous errors of at most 0.01 on each of these four stretches the ratio lies in \([99/26,101/24]\). In general, propagate positive interval endpoints through \(d-b\) and \(a-c\) separately, establish the ordering and a denominator bounded away from zero, and test the independent fourth measurement against \(ac/b\). Disjoint product intervals reject the elastic account for *all* positive masses. Equal masses could reproduce the example if the guide supplied \((\Delta E,\Delta p)=(1/2,1)m\). [Finite proofs](Coasts.lean) · [Exact calculations](read.py)

## What observer 2035 actually measured

At occupied junction 2035, two independently funded inputs arrive from 1940 and 2038 at credits 1 and 2. At credit 2 the junction pays two different neighbours. All twelve combinations of source marks and initial door passed with zero extra admissions at the junction. These records establish a two-input, two-output meeting. They give contact identities and counts at that meeting. [Paid junction books](../../matter/exchange/saturation-books.json.gz)

In a separate experiment the very same observer issues to 2044 and receives its reply directly. Station 2044 starts with one resident. In the intervals below it has received only from 2035 and makes the matched reply immediately after the identified incoming ticket, on that same local credit. The table shows **(issue, return)** credits at 2035. The early echoes repeat at all three initial caller doors. [Bilateral clock books](../frequency/books.json.gz)

| Pilot at 2038 | First door at 2044 | Successive prompt echoes |
|---|---:|---|
| Funded | 2 | (1,3), (6,8), (11,14), (16,19) |
| Unfunded initially | 2 | (0,1), (2,4), (5,8), (9,11) |
| Funded | 0 | (3,6), (8,11), (14,16) |

Take \(a^2\) from echoes 2–3 of row one, \(b^2\) from 3–4 of row two, \(c^2\) from 2–3 of row three and \(d^2\) from 2–3 of row two. The measured values are \((6/5,3/4,5/6,4/3)\). They satisfy \(ac=bd=1\) exactly and yield \((m/n)^2=5/2\) under the proposed substitution. Merely changing the pilot funding changes the second-to-third interval ratio from 6/5 to 4/3 with the same responder door and the same fourth and seventh question tickets. These windows were selected retrospectively on one fixed physical link across three preparations. The experiment supplies no four free coasts across one collision. Both timing and contact tests can pass on this law without weighing a particle.

Run `python3 -IBS read.py` here to reconstruct both comparisons from the earlier raw books. A physical difference of two masses would distinguish two invariant mass values in the enrolled sector. An electron–muon identification also needs independent charged-lepton gauge and spin readings, control of composites or internal excitation, and the mass measurements that distinguish these species. [Four-rate sector test](../weak_weights/LEPTON.md)

From the repository's `Lean/` directory, run `lake env lean ../model/candidate_laws/level_indexed_repair/experiments/particle_identification/joint/coast_masses/Coasts.lean` to verify the conservation and assignment implications.
