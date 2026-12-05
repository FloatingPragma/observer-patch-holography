# Which free field modes reach the named Level 13 seam?

On the settled `20261203-electric-seams-v1` Level 13 release, observer
0 and observer 67108864 share one mutually enrolled pentagon. Its
opposite hexagon is missing enrollment of 2–3. Following oriented
pentagons and hexagons across their shared sides reaches exactly
**six** mutually enrolled faces and **28** distinct seams. The face
aperture saturates two face-to-face steps from the pentagon. Every
archive reading checked on an enrolled side has the opposite sign
at its peer. Those are **changes** from the separately prepared
archive reference. All the chart's primary changes are zero except
the opposite pair −3, +3 on 134217730–201326593 in thirds of $e$.
In particular, a zero observed change on the named seam is not a
measurement of zero absolute electric field.
[Native chart and paired readings](aperture.json)

## Bound the low band before launching the pulse

Let $C$ map oriented face values to their signed incidence on
seams. The free face update uses $K=C^{\mathsf T}C$. The previously
qualified long-wave band has $0<\lambda\le1$. The measured
opposite orientations make $B=6I-K$ nonnegative. In the archive
chart the maximum row sum of $B^{20}$ is **5,236,423,713**, strictly
below $5^{20}$. Hence all its $K$ eigenvalues are greater than
one. This rules out a free normal mode in that band on this
connected chart, not all signals on the settled sphere. It does not
rule out a different carrier or clock attachment.
[Earlier low-band qualification and benchmark](../../expansion_packet/README.md)

## The smallest rebooked control within this chart

Keeping the same source pentagon, even offering every missing side of
the complete geometric radius-two ball (16 faces) leaves $K-I$
positive definite. At radius three there are 31 geometric faces and 15
missing sides. Test all subsets with zero through seven additional
bookings and keep just the enabled face component at the pentagon.
Fraction-free leading principal minors certify positive definiteness
of $K-I$ for every one of the first **9,949** subsets with at most
six bookings. Exactly one of the 6,435 seven-booking subsets gives
a 21-face component with a positive mode below one. The rational
Rayleigh upper bound is 0.99309255 when rounded. This is a bounded
minimum, not a search of all Level 13 apertures.

Offering all fifteen missing sides gives a less marginal 31-face
control with Rayleigh upper bound about 0.64046663. Both positive
controls are **changed enrollment**, not records of an acquired
low-band photon on the archived chart. New sides have missing
archive sign words and need an independently balanced test
preparation. A mode in the selected band alone does not establish
group delay, a moving reflector or a proper clock. The chart survey
pins the active native manifest, touches 80 named rows, and
fingerprints only those rows.
[Bounded exact search](minimal-rebooking.json) · [Survey code](aperture.py)

```sh
p=model.candidate_laws.reciprocal_seam.openwave.row_28.volume_readout.level13_field_signal
python3 -B -O -W error -m "$p.aperture" --verify
python3 -B -O -W error -m "$p.minimal_rebooking" --verify
```
