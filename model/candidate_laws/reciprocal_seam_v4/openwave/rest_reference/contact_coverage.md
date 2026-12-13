# Which Level 202 contacts can carry the stationary comparison?

Take the two homes of a contact listed in the [Collider directory](https://ldc.floatingpragma.ai/LSS/data/reciprocal_seam_v4/directory.json).
Can their **settled** loads and charges support a fresh sharp release where a
charge change would identify the exchange? The [receipt](contact_coverage.json)
answers for every directory key. Eligibility concerns the material and contact
only. The field, exterior, preparation, continuing clocks and detectors below
are supplied. None of these costs was measured in the primary archive.

| Records | Count | Certain from group alone | Upper bound |
| --- | ---: | ---: | ---: |
| Strict pairs | 12,501,370 | 12,501,370 | 12,501,370 |
| Quiet pairs | 372,440,984 | 0 | 372,440,984 |
| Abstentions | 53,038,830 | 0 | 0 |
| Core boundary slots | 62,787 | 0 | 0 |
| All in-core bookings | 52,699,118 | 28,537,207 | 28,747,429 |

The last row overlaps the others. The [directory writer](https://github.com/muellerberndt/large-defect-collider/blob/main/science/reciprocal_seam_v4/directory.py)
records primary comparisons once from the smaller row and bookings once from
the issuer. The [two-home census](https://github.com/muellerberndt/large-defect-collider/blob/main/science/reciprocal_seam_v4/census.cpp)
checks a unique issuer, enrollment, formation partners and reciprocal copies.
Exactly 1,962,373 bookings use the original strict partner. The other 50,736,745
are on quiet links, leaving 321,704,239 quiet pairs outside bookings. A quiet
primary comparison gives no settled charge difference by itself. Abstention
lacks a mutually enrolled link. Boundary slots lack a second core home.

## Which records discriminate?

V is vacant, C any of three colours, U upper, L lower and D double. Their
charges are 0, 1, 0, −3 and −3 in thirds. Only vacancies and singles enter
the [registered release](../../SPEC.md). A strict pair always settles to one
U and one L. Orient it from former D to former V. Both nonzero write signs
then mean UL, and a zero write means LU.

A booking suffix instead gives the receiver's settled charge minus the
issuer's, Δ. A held issuer is a single. A formed issuer is U or L.

* Between singles, every nonzero Δ qualifies. A held issuer facing a nonsingle
  has a vacancy for −1 or +3 and a double for −3 or −4.
* A formed issuer facing its partner always qualifies. With a third receiver,
  +1, +3 and +4 qualify. For +3 both LU and LV work. For −3 the comparison
  needs the receiver load to distinguish UL from UD.
* A zero booking has no charge contrast. Distinct colours or UV could still
  give a label comparison. This detector cannot resolve it.

The independent [issuer scan](eligible.json) counts 164,833 double receivers
among all 1,605,211 complete third-party triples. Even treating all 59 with
the original partner outside as additional doubles, at least
210,222 − 164,892 = **45,330** of the ambiguous −3 group qualify. This does
not locate them. At least **28,582,537 bookings** and **26,620,164 quiet
contacts** therefore qualify, giving **39,121,534 distinct strict or quiet
links** as a lower bound. The bounds concern individual experiments. They
count neither independent excitations nor simultaneous releases.

## What the two homes could compare

Reprepare the sharp labels on that one enrolled link with outward integer
reading E at the first home. Freeze other contacts, including any formation
partner outside the pair. Exact electric balance requires exterior sums
q(first) − E and q(second) + E. The local exchange preserves these boundary
accounts. The directory does not establish such compensators for each link.
A fixed divergence residual can support the change test without proving
absolute balance. A sealed isolated pair of nonzero total charge cannot
balance itself.

Compare the charge-transfer frequencies at matched continuing counts one
and two after release on separate copies, plus the calibrated odd exchange
outcome at count one. For g = π/4 and d = Δ(2E + Δ)/216, let w² = g² + d².
The [two-level comparison](formation_cost.md) gives

    P(n) = [g sin(nw)/w]²
    odd = 1/2 − d P(1)/g
    generator spacing = 2w
    sharp mean above the lower line = w − d

These equations use Δ of the follow-up exchange, including on strict pairs.
The examples use zero **pre-write** field on strict links, so E is 3 for UL
and 0 for LU. On bookings they independently set E = 0 **at release**.
These choices need not agree on overlapping entries. Neither an archived
change nor a directory suffix fixes an absolute field. The stationary mean
is relative to the low line of that same isolated sector. It can approach
zero as d increases. Sampled phases fold and contrast can fall below
resolution. The [clock convention](../row_02/planck.py) converts radians
per continuing count to nominal eV only conditionally. A common energy
offset is invisible and no rest mass follows.

From the repository root, run
`python -m model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference.contact_coverage`
for offline replay. Pass `--directory PATH` to check the original directory
digest, release manifest digest and counts summed over its page descriptors.
The [tests](test_contact_coverage.py) compare every routed example and
alternate fields with the native release and the three-reading inversion.
