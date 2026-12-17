# OW-14 · A charge profile reconstructed by seven receivers

**HOLD · Reciprocal Seam v5 · Local Partial · Expected ⚠️ for the profile.**
The mass order is open. No award, filing or change of pin is requested.
[Scientific assessment](https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/openwave/row_14/REVIEW.md) · [Illustrated comparison](https://floatingpragma.ai/experiments/reciprocal-seam-v5-openwave-14.html)
· [Proposed cell](CELL.md) · [Offline replay](DATA.md) · [Checklist](CHECKLIST.md)

The [published test](https://github.com/openwave-labs/openwave/blob/54a6e47987a948829da9086a06579c59dbdfeb08/MODELS.md#simplest-test-per-criterion) asks
for a heavier neutron and a positive core with a negative shell.
We test the signs on a calibrated nine-site preparation and report
the whole profile, including its **positive outer rim**.

## Locate the centre before reading its charge

The [seven receivers](https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/openwave/world/README.md) each take the first
report of every participating home on their own clock. Subtract the
earliest count among the active nine. Every receiver obtains the same
shell indices, 4,3,2,1,0,1,2,3,4 in guide order. On separate releases
both ends measure [mark and return delays](data/ruler.json). Half the
absolute difference of the two lags gives the same nine radii.
This agreement uses the specified isolation and visit counts.

## Prepare the comparison

Seat 8 carried a double in the archive. All ten homes start single in
this fresh comparison. Each v5 primary offer records equal loads.
The uniform tape lets the prepared charge and link alternatives interfere.
Hold the tenth companion fixed and retain its electric term. Holding label
4 leaves a neutral nine (N), holding label 5 a positive nine (P). Use each
arm's supplied least stationary price line. On fresh copies add the two
outward electric readings at each holder and compare the site means by
radius. The start is the holder's own release record.

| Arm | Centre | First shell | Second | Third | Rim |
|---|---:|---:|---:|---:|---:|
| N | +0.008564 | −0.239672 | −0.299705 | +0.149821 | +0.380992 |
| P | +0.152114 | +0.173607 | −0.033060 | +0.253451 | +0.453888 |

The means are in units of the declared charge. Each cut changes at most
once per period. On a repeating line its distribution therefore stays
fixed at every stop. The [method](METHOD_NOTE.md) explains the condition.

## Where the sign fails

Widening the neutral core by one link gives −0.231108. Recording just
the sign of the right link at release and ignoring
the answer changes the centre at count three to −0.085469. Copying
the left sign preserves the original reading there. The corresponding
uniform N mixture averages zero at every site. The [new primary control](https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/openwave/row_14/README.md)
also shows why the earlier mobile-vacancy comparison cannot simply be
reused. Its branches leave distinct load records.

For the complete ten, the N minus P duration price is +0.189704
radians per period. The short relative phase is −0.012761. The total
inventory is common but the parked companions differ. Neither comparison
assigns a rest energy to the mobile nine. A physical proton and neutron,
their mass ordering and a physical radius remain to be identified.

~~~sh
python3 -I -B openwave/14/v5/verify_manifest.py
python3 -I -B openwave/14/v5/headline.py
python3 -I -B openwave/14/v5/test_headline.py
~~~

[Premises](PREMISES.md) · [Version and source](PIN.md) ·
[Execution](RECEIPT.json) · [Review](REVIEW.md) · [Recorded probabilities](data/profile.json)
