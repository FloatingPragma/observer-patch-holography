# Do two launch homes reconstruct the same material position?

**2a → 2b.** Two teams using different nine-holder trees agree on the
bearing to a new home M when they require one orthogonal map to reverse
all paired endpoint readings. The local angles and every tested closed
path admit other ranges. In particular the [material chart oriented from
G](rail_chart.md) has a consistent extension to the same contacts.

[Replay](rail_glue.py) · [Counts and registration](rail_glue.json) ·
[Independent checks](test_rail_glue.py) · [Finite identities](RailGlue.lean)

## What each team measures

These are v4 follow-ups on Level 202, radius 3,000, release
`20261203-electric-seams-v1`, seed 2026120202. The run manifest SHA-256 is
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
The receipt binds the local contact extract and [rail registration](rail_signals.json)
by digest. It preserves the rail names GABCDEHJKLF. M is 1597177785.
KM has ports 3 and 0 with priority 45. LM has ports 1 and 2 with
priority 25. The mounted check reads the twelve relevant holder rows,
including the registered offers, port labels and priorities in both directions.

| Team | Induced tree | Launch | Uniform terminal return range | Three paired contacts used for calibration |
| --- | --- | --- | --- | --- |
| West | GABCDEJKM | J | 0 through 9 | BA, BC, BK |
| East | ABCDEHLFM | L | 2 through 14 | ED, EH, EF |

Start one positive at the launch home, with the other positions vacant
and zero interior flux. At a terminal stop measure the signed polarizer
at the departure end of each oriented edge. Use twelve matched colour
launch settings and independent copies for each comparison.
Each team reads only its own counts. The two cuts never occur in the
same evolution. Their union supplies the geometric cycle comparison.
Returns index the sampled preparations. They supply no elapsed duration.

The replay verifies the same arrival amplitude for all three colours,
including an independent check of the final exposure using the registered
sector evolution. Under this factorization conditioning on arrival
preserves the tag. The recorded bins are miss, pass, opposite, other.
For the signed contrast divide pass minus opposite by the number detected.
On \(2^{24}\) trials per setting the smallest detection counts are 462,296
west and 856,410 east. Conditional Hoeffding radii
\(\sqrt{2\log(2\cdot384/.0005)/N_{\rm detected}}\)
are below .00786 and .00577. Each interval selects one member of
the supplied alphabet \(\{-1,-c,c,1\}\) with \(c=1/\sqrt5\).
The simultaneous failure allowance is .0005.

## One common change of frame

Let \(v_p\) denote the row of twelve decoded contrasts divided by two
at local port \(p\). Without consulting port numbers the western team
uses the three pairs at B. The eastern team independently uses the
three at E. Each seeks one orthogonal map \(R\) taking every outward
reading to the negative reading on the opposite end. The measured rows
give
\[
 Rv_0=-v_3=v_0,\qquad Rv_2=-v_1=v_2,\qquad Rv_8=-v_{10}.
\]
The Gram of \(v_0,v_2,v_8\) has diagonal 1 and other entries \(-c\).
Its eigenvalues are \(1+c,1+c,1-2c\), all positive. Matching the
three independent rows uniquely fixes \(R\) on this span. The matching
preserves their Gram and is reflection across the first two directions.
With \(N=(v_8+v_{10})/2\) we have \(|N|^2=(1-c)/2\).
Every remaining directed contact satisfies the same endpoint test.

Both teams take the incident reading at even graph distance from B and
its reflection at odd graph distance. Reversing an edge negates the
result. Summing along paths then gives a position relative to any chosen
home, up to translation. The teams agree on A,B,C,D,E and M after they
identify B and the launch settings. The path BKM and the path BCDLM
lead to the same M. Each team also repeats the calculation with every
local position as origin. An artificial sign reversal on the held KM
record preserves detection counts and fails the reciprocal comparison.

By contrast, summing the raw readings outward from J and L gives
matching ABCDE positions after aligning B, with opposite normal signs
at M. The squared mismatch is \(2(1-c)\), despite identical
\(|AM|^2=5+4c\). Within the western data, summing raw readings outward
from G gives \(|JK|^2=3+6c\) and outward from J gives \(5+4c\).
These are changes of reference on the measured links. They do not
establish any change in the physical separation of two homes.

## What path closure decides

On BCDLMKB the sum of directly oriented raw readings is \(2N\).
With a sign chosen for each branch and the opposite sign on reversal,
the loop closes exactly when K and L have equal signs. All eight of the
sixteen choices that satisfy this condition survive, giving four
possibilities up to common reflection for labelled points.

For a larger consistency check transfer a port's measured bearing to
that port label throughout the bounded second neighbourhood in
[the extract](strand_chart.json). This is a supplied extension of
the calibration. Only the two trees have fresh polarization measurements.
In the basis \(v_0,v_2,v_8\) the increments after the common comparison
are signed coordinate units. All 910 complete positive contacts join
types \(\{0,2,8\}\) and \(\{3,1,10\}\) in the G component.
Two isolated rows have no complete contacts here. Integer summation
gives distinct positions for 720 holders and verifies the differences
on every edge, covering 191 independent cycles. The three integer
coefficients sum to 0 or 1. Thus 359 and 361 positions lie on two
parallel planes. The rank-three local ruler does not establish a
three-dimensional volume filled at larger scales.

To see what the local evidence leaves open, write \(n\) for the third
integer coefficient and replace \(nN\) by \(f(n)N\), preserving the
component parallel to \(v_0,v_2\). For \(f(0)=0\) and consecutive
increments \(\pm1\), every vertex has at most one incident edge with
a normal component. Its star is unchanged or reflected. All loops
close by construction. The in-plane projection of \(v_8\) is
\(-(1+\sqrt5)(v_0+v_2)/4\), which keeps distinct integer triples
distinct by irrationality. The bounded component covers integer levels
−14 through 11. Independent choices of the 25 signs therefore give
at least \(2^{24}\) labelled metrics up to common reflection.
An isometry fixing the three noncollinear G,A,B positions can only
keep or reverse the normal uniformly. In particular \(f(n)=|n|\)
agrees with the positions oriented from G on all twelve locations.
This extension fixes the branch convention independently of the
path used to sum subsequent displacements.

## A comparison that distinguishes the hypotheses

At the western BK analyzer with launch setting 10 and the eastern EF
analyzer with setting 8, the measured signed contrasts are −.447959
and −.447467. Using those records directly as the products of AJ with
BK and DL with EF gives \(-c\) and the G-oriented distances.
The common change of frame gives \(-1\) for both geometric products.
This separates two hypotheses about what records should count as
spatial comparisons between different sites.

The same launches give unit signed contrasts at AJ and DL.
Applying the reflection to the delivered polarization there would
predict \(c\). The field of material frames and the observed
polarization transfer therefore need separate interpretations.
A properly calibrated light range could test which geometry applies
to propagation on these contacts.

## Replay

From the repository root, omit the mounted check on machines with
only the recorded input files.

```sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
.venv/bin/python -B -m "$m.rail_glue" --verify-mount | cmp - "$k/rail_glue.json"
.venv/bin/python -B -m pytest -q "$k/test_rail_glue.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/RailGlue.lean")
```
