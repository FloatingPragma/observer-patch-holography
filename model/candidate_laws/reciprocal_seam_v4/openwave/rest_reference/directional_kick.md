# Three early responses and one direction of drift

**On entry 1235 the first two writes distinguish three independent
phase gradients on the same charge.** That response is asymmetric.
A continuing particle on the specified periodic path can drift only
along one direction. Even the nine paths together supply at most two
drift directions in the common signed port convention.

[Readings](directional_kick.json) · [Program](directional_kick.py) ·
[Checks](test_directional_kick.py) · [Four-seat calculation](test_kick_formula.py) ·
[Port extract](directional_ports.json)

## 2a · What three kicks change

Use [the one-lower follow-up](sharp_return.md) on Level 202 r13952,
release `20261203-electric-seams-v1`, campaign `20261213-v4-r13952-01`,
shot 0, seed 2026120202. The manifest SHA-256 is
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
Keep the archived contacts and the supplied balanced exterior. Each
of the four uniform field settings gets both standing branches. Prepare
the same two-site ray in four cells with alternating sign, using the
[local reconstruction](blind_gap.md) with the cell indexed from seat 1.
Cutting the first and last cells in half leaves four copies of each
component. Normalize the launch by dividing amplitudes by two.

Use the signed [port convention](../row_27/guide_scale.py) with positive
axes 3,1,10 and negatives 0,2,8. This supplies slots for programming the
phases. No physical length or right angle is inferred. Verify forward
ports 0,1,8,1,0,1,8 and their reciprocal slots. Put the origin at seat 1.
For each phase covector q multiply the amplitude at seat j by
exp(±iθ q·xⱼ), including the corresponding electric writes. Then release
without intervention. Use θ=.02 on the three coordinate covectors.

For j = 2,3,4 the holders compare their terminal charge bits on each
copy. Let Jⱼ be four times the gain in probability strictly to the
right of j between the launch and two continuing writes. These are
three separate central cuts. The factor four gives a unit cell weight.
Take the difference between opposite kicks divided by 2 sin θ. This
gives the exact derivative at zero since the kick takes just two values
one unit apart on seats 2 through 5. Only those four inputs reach the
tested contacts. The outer cuts fire first and only the central cut
fires in the second layer.

Weight the three derivatives by the corresponding step vectors
(−e₃, e₂, −e₁) and add. For f=−1 on the positive branch the columns
for the three kicks give the following response in the paired slot
and phase coordinates.

    B = [  .0062521   0           0         ]
        [ −.0213421   .0062521   −.0036622  ]
        [  0          0           .0062521  ]

The smallest singular value across all eight cases exceeds .001675.
For exact launch and absolute error ε=10⁻⁸ per terminal cut probability,
each entry costs at most 8ε/sin(.02), giving matrix norm error below
.000013. The asymmetric entries exclude a Hessian of a scalar energy
in these coordinates. B summarizes the three central transfers only.

**Controls.** The [four-seat calculation](test_kick_formula.py) removes
both ends and reproduces all 96 signed comparisons. For g=π/4,
d=(2f+3)/72, w²=g²+d², put h=d sin(w)/w, C=cos w, H=√(1−h²)
and p=(g sin(w)/w)². With branch sign ± put t=±p|h|/H and σ=sign(th).
Multiplying the two local gates and differentiating the gain gives

    B = t [I − e₂ (2H(H+σC), 0, 2H(H−σC))].

Here e₂ is a column. Reversing the detuning exchanges the two off-diagonal
coefficients at fixed branch. Two reserved kicks (1,0,−1) and (1,1,1)
at θ=.13 agree with the linear prediction after sine normalization.
Both give a response even though neither changes the long-range pitch.

## 2a · Recover the longitudinal curvature from three probabilities

Holder 1370899719 at seat 4 can ask just one question at its second
continuing write on three preparations. From a sharp launch at seat 2
the probability at 4 is p², by two consecutive hops. From the standing
launch apply opposite quarter turns along e₂. Write the two terminal
probabilities as P₊ and P₋. This kick is constant within each first
contact. The earlier probability at seat 4 therefore cancels. Only
3–4 crosses the central cut and t = 2(P₊−P₋). A separate read at write
one checks the cancellation. This reduction to three rates requires
the prepared standing ray.

For the [uniform dispersion](../row_02/three_cells.md), sin(δ/2)=|h|.
Thus on the positive branch t=p tan(δ/2) and

    Ω″(0) = p / sin δ = (p²+t²)/(2t).

The negative branch reverses the sign. The two magnitudes are
19.993865 and 6.667002 squared cells per sweep. At 10⁻⁸ error per
probability with exact preparation the curvature error is below .00014.
The reciprocals agree with the [two sharp returns](sharp_return.md).
The small initial slope t and the branch curvature differ because the
moving eigenvector changes with pitch.

## 2b · Why the three responses cannot establish a spatial mass

A finite eight-seat segment bounds all displacements. Now explicitly
extend both the uniform electrical contacts and the four-step material
pattern of 1235. At four steps the displacement is d = (−1,2,−1).
For cell m of two seats, either seat has position m a + b with
a=d/2 and b bounded and periodic in m with period two. Hence every
mean displacement differs from a times the mean cell displacement
by at most twice the maximum norm of b. Divide by the number of sweeps.
Any sustained centre velocity is parallel to a.

For a narrow standing packet a small kick Q adds pitch Q·a with a
two-cell modulation. The modulation is the identity plus a term of
order |Q|. It adds the other harmonic at pitch Q·a+π with weight of
order |Q|². The opposite simple branch gains only second-order weight
as well. For the long-time mean followed by the narrow-packet limit
the linear response is Ω″(0) a aᵀ, of rank one. Indeed the periodic
Fourier decomposition evolves each component by its eigenphase.
Differentiating the phase gives the term growing with time in the
mean cell displacement. Derivatives of the smooth spectral projections
stay bounded near the two pitches. Both reserved kicks have zero
pitch shift and mix only 0 and π in the monochromatic limit. All
branches there have zero velocity by the cosine dispersion.

**Nine guides.** The [port extract](directional_ports.json) and the
[recorded slot pairs](spatial_inputs.json) verify that each of the
63 steps is a signed basis vector and the signs alternate on each path.
Therefore (1,1,1)·x takes only two adjacent values on any continuation
preserving that alternation. For a fixed inventory of charges qᵢ with
total Q≠0 the centre of charge moves in this projection by at most
Σ|qᵢ|/|Q|. The bound also holds in expectation. A body centre at bounded
distance from it has the same zero projected drift. The nine central
four-step displacements span exactly a plane. For instance the first
two are (−1,2,−1) and (−1,−1,2).

The shared-frame claim assumes a common transport of those slot axes.
A common invertible change of basis preserves rank. Independent rotations
of disconnected apparatuses require their own comparison. These paths
leave open other networks, turns, clocks and physical distance rules.
Neither bound constrains all motion in a reconstructed spacetime.

Run from the repository root with
`.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference.directional_kick`.
The optional `--mounted` rechecks the path keys, slots and priorities
and extracts the eight port triples for each guide.
