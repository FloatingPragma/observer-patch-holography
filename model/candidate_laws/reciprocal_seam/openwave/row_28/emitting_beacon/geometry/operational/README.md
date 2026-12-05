# Which light and clock readings would identify a local geometry?

One observer's elapsed proper time fixes the scale on one tangent, not
the metric in every direction. On a **local reporting chart** with four
coordinates, each independently identified direct null ray gives one
homogeneous linear test of its ten symmetric metric coefficients,
$v^{\mathsf T}gv=0$. Nine independent tests give the metric up to scale.
A proper-clock tangent $T$ with $T^{\mathsf T}gT=-1$ fixes the scale.
The conditions apply to tangent vectors with separately identified
components in one chart. They cannot be filled in by assuming a target
light speed, density, or dimension from the archived event count.

## Exact checks that separate the ambiguity

- On an affine reference chart, the central clock and the two axial rays
  in each of three spatial directions give rank **seven**, not ten.
  A metric with spatial cross-term $g_{12}=3/5$ gives all seven of
  those readings unchanged while assigning **four fifths** of the original
  proper four-volume to the same chart cell. The two metrics do not
  preserve the entire light cone or every causal pair; the foil
  isolates what those seven *instrument readings* leave open.
- One independently measured mixed ray suffices to distinguish this
  pair. A pulse with label displacement $(3,4,0)$ has direct duration
  $5$ on the flat control and $\sqrt{197/5}$ on the shear control,
  in the first chart's units. The axial calibration and local clock
  stay fixed. Two other mixed rays, one per spatial pair, remove the
  remaining shear choices in this test frame.
- With all nine rays and the clock fixed, an entirely held tenth ray
  satisfies the predicted null equation in both observer charts. A
  different held direction is rejected even when all ten design
  coefficients in each fitted row are allowed independent errors up
  to $1/2000$. This is a reference precision test with an exact
  clock normalization and an exact held vector, not a precision
  assigned to the archive. The inverse-matrix bound gives entry
  errors on $g$ of at most $1/79$. The spectral error is then at
  most $4/79$, protecting Lorentz signature and bounding the local
  four-density between $(75/79)^2$ and $(83/79)^2$ in this chart.

The second chart has a different choice of labels. Pair four linearly
independent common displacements by their event identities in both
charts. These fix the overlap matrix without aligning clock zeros
or using the metric coefficients. Hold out a fifth displacement.
Under an overlap transition $dX=J\,dX'$, covariant metrics agree if
$g'=J^{\mathsf T}gJ$. The reference uses $|\det J|=6$. The
coordinate density $\sqrt{-\det g'}$ is six times the old density.
The same coordinate cell occupies one sixth as much $X'$-coordinate
volume. Both charts assign it the same **proper** four-measure.
That measure describes agreed timing and direction relations, not
the contents of a pre-existing container.
[Exact rank, dimensions, and held records](null-frame.json)
[Finite coefficient proof](NullFrame.lean)

## A next comparison on the existing reader

The Level 1 emitter experiment recovered signed marks independently
at 4–8 and 10–13 from emitter 2–5 and used three local hands to detect
source chirp and receiver duty. It did not make those hands proper
flight clocks or turn the sampled response into direct rays and
calibrated bearings. The Level 1 observer-13 round-trip survey also
found held reports that disagree with the reciprocal-range trade
between stations. An arrival admitted by the relay protocol is not
automatically an optical null read.
[Independent Level 1 hands](../../native/README.md) ·
[Shared range checks and their missed predictions](../../../../row_26/SHARED_GEOMETRY.md)

For the smallest next discrimination, qualify one mixed-direction leg
on the **same** local book aperture as the axial candidates. Identify
it by paired signed field marks, repeat at both ends, and deliberately
hold one report to separate publication from the raw flight read.
Independently qualify the local bearings and the overlap transition.
Freeze the axial clock calibration before asking if the mixed leg
agrees. Do not use an axis inferred from the desired geometry as a
measured bearing. If that first leg works, add only enough distinct
directions to certify rank nine, then test the tenth and the
transition across a second observer. The rank is the condition,
not a requirement that a real aperture have this exact reference
arrangement, nine distinct senders, or synchronized clocks.

A local reconstruction gives the four-volume of a cell exactly in
the affine control. It does not justify an integral over a large
causal interval without measuring or bounding the metric between
sampled cells and verifying that the same signal order defines the
two interval tips. If the effective geometry is not affine, these
are tangent measurements and a subdivision or regularity error is
required. Clocks plus finite directional probes constrain the
geometry where they reach. No event-density or cosmological claim
follows from this control.
[Existing event-frame soldering contract](../../../../../../../../Lean/docs/C2_EVENT_FRAME_SOLDERING.md)

```sh
python3 -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_28.emitting_beacon.geometry.operational.null_frame --verify
```
