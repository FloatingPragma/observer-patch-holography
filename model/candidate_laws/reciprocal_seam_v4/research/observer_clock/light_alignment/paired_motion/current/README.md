# Does the paid charge respond to a change of orientation?

**Two observers recover a doublet near .159226 radians
per matched count.** Phases on the charged paths alone
give two rotations whose orders nearly reverse the sign.
The reading requires a coherent combination of three
currents in the motion law. It fails the free response
test. Charging the missing directions instead raises
the lowest price to .335130.

[Design and held test](PLAN.md) · [Current rule](LAW.md) ·
[Angular records](ANGLES.md) · [Charge and reversal](CARRIER.md) ·
[Replay](experiment.py) · [Checks](test_current.py) ·
[Algebra](Current.lean)

## What do the two homes compare?

Use [the same registration, preparation and clocks](../README.md)
on Level 202 radius 3000 of `20261203-electric-seams-v1`,
seed 2026120202. The manifest SHA-256 is
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
The replay reports both extract digests. Observer 0 at
1597151118 rounds the reconstructed optical positions to
the steps (√3,1,1)/2. Home 1597151106 uses signed arrivals.
The 11778 rounded points agree. Ground the electric returns
at each home separately. Use one vote per terminal, the
shared mean hold and the same measured neutral relay
weights. Each counts continuing records after its own
release. Their matching is supplied. The coverage is the
finite paired survey.

The archive supplies registrations. The coherent outputs,
controls, prepared memory sector and stationary columns
belong to an alternative calculation. The native v4 law
continues to act on its isolated trees. The joint generator
below and the [charge tag](CARRIER.md) are additional
designs. A time reversal test excludes using the two
sharp placements themselves as the entire rotating
pair if both charge reports must be even. A transported
binary record passes that test without changing the table.

## What does the meter resolve?

Use the [rectangular work detector](law.py) J, including
the holding price and every unused port. Verify J†J = H
against the independent expression for the generator.
The largest row sum of absolute discrepancies is below
6 × 10⁻¹⁵. The [pulse](../reader.py) evolves a prepared
column and its initially blank output records under
off-diagonal blocks J and J†. Use the same supplied gain
as in the [work calibration](../WORK.md). The detector
transfers with probability sin²(t√E) on a line E. The
calculation uses the rectangular matrix directly.
The spectral cuts below lie inside the first increasing
branch for two counts. Predict 4p(1−p) from the two-count
rate p before using the four-count records.

| Missing directions | Home | Transfers at 2 | Inferred energy | Transfers at 4 |
| --- | --- | ---: | ---: | ---: |
| Inactive | 1597151118 | 4298395 | .158872–.159377 | 8383215 |
| Inactive | 1597151106 | 4298632 | .158883–.159388 | 8383275 |
| Charged | 1597151118 | 7037047 | .334603–.335598 | 4535611 |
| Charged | 1597151106 | 7035746 | .334481–.335475 | 4534003 |

These are synthetic independent counts, 8388608 copies
per stop. The two-sided Hoeffding intervals use risk
.0025 per frequency. Both predictions include the
four-count frequency within the combined counting
allowances at each boundary setting. The separate
homes share the pulse gain, launch prescription and law.

## What bounds a purchase?

| Missing directions | Separate current outputs | Single current output | Mean hold |
| --- | ---: | ---: | ---: |
| Inactive | .16417073 | .15922613 | .15049088 |
| Charged | .33788368 | .33512957 | .15610755 |

The hold column applies to the single output, with
orthogonal residuals retained in both cases. The
[spectral check](LAW.md) and electric allowance give
intervals [.15922610,.15922615] and [.33512954,.33512959].
On the [reversible purchase](../WORK.md) from blank,
use the product of the two proposed ground columns on
separate sign copies with a shared ground. Pay both
controller bases. For lower and upper prices L,U per
copy, grant credit 2U + 1/108 above base. A refusal costs
more than this threshold, hence success is at least
(credit−2U)/(credit−2L), above .99999 here. Adding
1/108 per charge forbids this purchase. Opposite shifts
on the two signs escape a pair-only test. The readout
of the individual price uses the independently specified
meter with the same absolute convention as the generator.

The largest scalar kinetic cost is at most twice the
maximum row weight 3π/8. Combining three components
increases the kinetic bound at most threefold. With
holds below .6 the total is below eight per copy.
The tag construction adds at most π/2 off the equal
arm sector. Credit twenty covers two complete registers
above bases. The route reserve, field adjustment, work
ports, external phase sources and operation of the
filters are separate apparatus. No controller overhead
is inferred from the stationary price.

## Can this line be free?

Compare the observed signed work curvature K with the
symmetric position derivative per count along each
direction, using the [clock test](../MOTION.md).
Use the same initial column for both. In the first
eigenvector v, form u along each axis by multiplying
v by position minus its mean. For a direction with
column u the two readings are

    K = 2 Re ⟨u,(H−E)u⟩,
    C(t) = −2 Im ⟨u, exp(−it(H−E))u⟩ / t.

The opposite partner has the same symmetric forms by
time reversal. The extreme ratios of C(t) to K over
the immediate reading and counts 1, 2 and 8 give
[.48344,1] with missing directions inactive. The
best common scale misses by 34.82%. Charging them
gives [.52528,1] and 31.12%. The [angular comparison](ANGLES.md)
also fails. The measured price is sensitive to the
confinement. Neither candidate establishes free electron
rest energy, a common signal speed or a conversion to
laboratory mass.

There is a structural limit to extending this same test
to later stops. For a lowest line with gap δ, expand u
over the energy increments d. Each term in K is weighted
by 2d. The corresponding term in C(t) has weight
2 sin(td)/t. Terms at d = 0 drop out of both. Thus

    |C(t)| ≤ K min(1,1/(tδ)).

The two spectral checks allow δ = .0027 and .0048
respectively. At 750 counts even the first bound forces
the ratio below one half. This holds for every direction
with positive curvature. It explains why indefinite
constant recoil is the wrong inference from an isolated
line in a bounded survey. It does not account for the
observed loss at eight counts. A bulk mass interpretation
requires an independently justified range of distances
and times over which the boundary cannot produce the
observed work and motion.

## Replay

From the repository root in the model environment

```sh
export OPENBLAS_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.research.observer_clock.light_alignment.paired_motion
python -B -m "$m.current.experiment" --audit
python -B -W error -m pytest -q -p no:cacheprovider --pyargs "$m.current"
```

Omitting `--audit` skips the two large factor checks.
The column residuals alone locate lines without
certifying that they are the lowest.
