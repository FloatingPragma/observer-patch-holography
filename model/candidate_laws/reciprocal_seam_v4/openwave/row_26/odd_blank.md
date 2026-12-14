# Can the active sign alone weigh a separation?

At a stop with one active contact, two guides can exchange work while
the first guide's **entire odd/even histogram stays fixed**. Its gap
frequency rises, even though neither its free sweep phase distribution
nor its conserved duration distribution distinguishes the transfers.
A second binary reading, from a randomly chosen electric cut, recovers
the missing mean work. This is a conditional result about the guide
generator, in radians per active count.

[Inputs and preparations](../row_13/steer_gap.md) · [calculation](odd_blank.py) ·
[certificate](odd_blank.json) · [checks](test_odd_blank.py)

Use the two copies from that experiment with identical writes and
parked exterior. Compare them just before D, after three visits from A
or any whole sweeps later. Only 1557804864 and 1557804352 are due.
The other cuts still contribute to the measured electric price.
These are prepared follow-ups on the radius 7,904 Level 202 guide.
The receipt pins the manifest and [calibration bank](../row_13/steer_gap.json).
The new transfer is predicted from those readings. It is not an
archived event or a new propagation of the ten holders.

## A comparison with a controlled null

Start both copies on the same stationary line x. Ask for S, the
vacancy between two alternating colour triples as in the linked test,
or O, the odd sign of the due exchange including the electric write.
Use either question Q with equal probability. Apply a phase to the
second copy only, giving y = (I−Q−isQ)x with fair sign s. Then apply
cos θ I + iτs sin θ W with W swapping the complete guides. Supply both
operations coherently. Compare first-guide means on all trials, ignoring
the random settings at the receiver. Use independent copies for
incompatible readings.

For any reading B put

    D(Q,B) = ⟨QB+BQ⟩ − 2⟨Q⟩⟨B⟩,   p = ⟨S⟩,   o = ⟨O⟩,   c = D(S,O).

At fixed Q the difference between τ = +1 and −1 is sin(2θ) D(Q,B).
Expanding the two joint amplitudes, the squared terms cancel. The
interference term after averaging s is the expectation of B against
Q|x⟩⟨x| + |x⟩⟨x|Q − 2⟨Q⟩|x⟩⟨x|, times sin(2θ). It vanishes for every
spectral projector for which x is an eigenvector. This includes the
free phase and [conserved duration](../row_13/slot_floor.md) on the
chosen lines. Recording Q before the phase and forgetting the result
also kills the interference, now for every B.

Draw the sign τ with mean 2t for S and −2kt for O, with −½ ≤ t ≤ ½.
Freeze k = c/[2o(1−o)] separately on each line **using only sign and
gap calibrations**. The slope in t equals the full endpoint contrast

    ΔB = sin(2θ) [D(S,B) − k D(O,B)]/2.

Thus ΔO = 0 exactly at ideal calibration and
ΔS = sin(2θ) [p(1−p) − kc/2]. Setting k to zero restores a sign
response above .00033 on all four lines at θ = π/4. The sign
histogram here excludes the random settings. A joint record with
those settings or with other link observables can carry more information.

## Independent work bound

Let E be the sum of all nine cut squares in thirds divided by 108,
μ = ⟨E⟩. The active generator up to the common parked term is
H = E + (π/2) O. W preserves the sum of the two generators, so the
second guide has the opposite work contrast. Donor and controller
preparation costs are outside the transfer balance. Use unnormalised
joint rates V and U after yes and no on S. Then c = (1−2p)o + V(O) − U(O).
S commutes with E, hence D(S,E) = 2[V(E) − pμ]. In particular U(E)
is held back and predicted as μ − V(E).

No measurement of the post-O electric distribution is needed. Write
G = E − min E. In a pair of orders connected by the active exchange,
G has entries a,b. Each anticommutator of G with O or I−O has least
eigenvalue (a+b)/2 − √((a²+b²)/2). The same lower bound holds with
internal labels since exchange identifies paired order spaces unitarily.
Within equal charge orders G is scalar and both products are positive
semidefinite. Enumerating all 1,260 N and 840 P charge layouts gives
min E = 12/108 and 11/108 respectively, incoming cut 0 and −3. The
integer check bounds the negative part by δ = .019 in both cases. Thus

    −2o(μ−min E) − δ ≤ D(O,E) ≤ 2(1−o)(μ−min E) + δ.

With .000002 absolute uncertainty per input reading, including preparation
and rounding, c and D(S,E) each lose at most four times that error by
the formulas above. The receipt allows the larger of the true and
nominal k and includes the residual |ΔO| < .0000041 at the frozen
nominal setting. Pulses and angle are ideal. At θ = π/4 the predictions
are as follows, with a second angle held at π/8 without recalibration.

| Line in bank order | ΔS exceeds | ΔH interval | Held ΔH interval |
|---|---:|---:|---:|
| N first | .00150 | [.000082, .000376] | [.000058, .000266] |
| N second | .00286 | [.000448, .001230] | [.000317, .000870] |
| P first | .00366 | [−.000364, .001012] | [−.000258, .000716] |
| P second | .00247 | [.000110, .000587] | [.000077, .000415] |

The P first bound leaves the work sign open. The two N predictions
remain disjoint at the held angle. The checks use the measured
complements, including the separately normalized first-line comparison,
and verify the two-angle circuit on a small noncommuting example.

## Which entropy?

The binary odd entropy is stationary at the exact null. To weigh the
electric part instead, choose one cut uniformly before each trial.
Read its flux F in thirds and report yes with probability F²/36,
discarding the cut index. Every admissible layout has |F| ≤ 6.
The yes probability C obeys E in mean = 3C. At t = 0 and θ = π/4,
C₀ = (7μ + ⟨TET⟩)/24 with T = I−2O. Indeed the donor loses coherence
between Q answers, which leaves E unchanged on the S arm and averages
E and TET on the O arm. At π/8 the weight of TET in the mean electric
price falls from 1/8 to sin²(π/8)/4. Thus .03 < C₀ < .16 from the
same layout bounds. Calibrate C₀ at each angle. For binary entropy in
nats the exact tangent is

    ΔH = 3 (d entropy / dt at 0) / log((1−C₀)/C₀) + (π/2) ΔO.

The last term vanishes at ideal balance. This is the first law for
that explicit coarse record, with the factor three from the cut price
and detector. It does not establish the entropy of a spatial ball,
a covariant stress tensor, an area response or a rest mass. Those
identifications still need independent observer comparisons. In
particular a null on the sign alone says nothing about all readings
of the two active holders.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
python -B -m "$m.odd_blank"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_odd_blank"
~~~
