# Does retaining the centre reading preserve the booked gauge comparison?

**Yes on the protected five-level interface.** With one carried credit, all
five inputs reach holder 1 from 3 in two vacancy ties. The original booked
comparison then reproduces all 904,320 calibrated probabilities. If a pointer
first copies the centre reading, chart 30 loses two of its twelve directions.
A further vacant link with zero centre reading blocks every input.

[Calculation](study.py) · [Receipt](result.json) · [Checks](test_study.py) ·
[Local rule](../centre/rule.py) · [Electric comparison](../work/CODE.md) ·
[Gauge theorem and limits](../../GAUGE.md)

## Preparation and return

Use fresh copies on enrolled Level 1 contacts of release
`20261203-electric-seams-v1`, seed `2026120113`. The mounted manifest
SHA-256 is `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.
The archive supplies the connections. The launch, protection, visits and
readout are supplied. These are calculated probabilities.

Holder 3 prepares the equal-weight [balanced reference](../../CELL.md#source-and-reference).
The other four labels in ascending order are held at 0, 4, 7 and 5 along
3–0–4–7–5. Extend the held electric readings by the corresponding partial
sums of Y modulo six, with Y=2 for each colour and −3 for either weak input.
Both sums vanish over all five stocks. The held electric squared sums are
23 for a colour input and 14 for a weak one. The held centre prices are
respectively 3 and 6. Use the calibrated reference with any held phases
undone. The tie calculation uses the stated T and assigns no conversion
from a centre price to a measured phase.

Start 3–1 with f=0, reserve 9, z=0 and one credit on the single. Two visits
of T=(I+iS)/(1+i) give the paid exchange S. On separate launches read
holder 1's load and both ends of the link. On the gauge trials keep every
record coherent, including the credit and reserve.

| Input | Arrival f | Reserve | Arrival z | Credit |
|---|---:|---:|---:|---:|
| Colour | −1 | 8 | 4 | 0 |
| Weak upper | 0 | 9 | 3 | 0 |
| Weak lower | 3 | 0 | 3 | 0 |

Zero credit blocks all three cases. Reserve eight with one credit blocks
the lower. With the stated funding the received stock and its records
form an isometric image of every input matrix unit. The Bell comparison
against the held reference succeeds with probability one. An unread copy
of z distinguishes colour from weak and reduces that probability to
(3²+2²)/25 = 13/25.

For input i and booked output k, the two original detector arms preserve
Y, including the weak flips. Supply a coherent driver retaining only the
net electric draw qᵢ−qₖ. Book the full return to 3. It restores z=0 and
credit one for all thirteen within-block matrix positions. Each final
link carries f=qₖ−qᵢ and reserve 9−f². Summing over the three residual
sectors gives the [original signed detector](../../delivery.py), including
the unread final link. Copying z **before** return splits the eleven
zero-residual entries into groups of nine and two. Nothing is filtered.

| Chart 30 | Raw rank | Corrected rank | Joint rank | Largest probability shift |
|---|---:|---:|---:|---:|
| Coherent return | 9 | 10 | 12 | < 5 × 10⁻¹² |
| Unread copy of arrival z | 5 | 9 | 10 | .168492 |

The hash-checked comparison covers 120 charts × 157 trials × 24 blades ×
two arms. The smallest retained joint singular value on chart 30 is
.00410136 at rank tolerance 10⁻¹⁰. These are numerical checks on ideal
probabilities, without a finite-sample precision claim.

## Can the detector travel farther?

Add a second vacant link 1–18 with the same electric funding. Supply a
balanced centre circulation of z around 1–18–28–66–25–1. The return part
of the loop stays fixed. This changes the initial centre resources. After
the first transfer the single has zero credit. The next crossing requires
price(z) ≥ price(z−Y).

| Initial z on 1–18 | Labels reaching 18 |
|---|---|
| 0 | None |
| 1 or 5 | All five |
| 2 or 4 | Colours only |
| 3 | Weak only |

For 1 and 5 both paid returns restore the initial centre readings and
credit. Both traversed links have the same electric residual, so tracing
all final records groups exactly the same matrix entries as above. The
same five-level detector works at 18 under those preparations.

This limitation extends beyond two visits. With only one mobile single,
one credit and initially zero z on every active edge, **no vacancy-tie
schedule can take it beyond a neighbour of its launch site**. Each moved
branch spends the credit on its first edge. At the destination only the
marked return edge permits another move, restoring the initial readings.
The stay branches preserve the same alternatives. This induction excludes
extra stocks, centre preloads and external interventions.

## When a held stock also receives visits

With a one-credit difference the [credit relay](../centre/rule.py) acts
on two singles only inside the same block. Its control projector is
P₃⊗P₃ + P₂⊗P₂. It commutes with every one of the twelve booked generators
on either input, as checked directly. It can still reveal the block.

Offer 3–0 before the two delivery visits. The first held stock at 0 is
always a colour with zero credit. With 0, 1, 2, 3 or 4 prior visits the
arrival probabilities for each colour are 1, 1/2, 0, 1/2 and 1. Both weak
labels always arrive. Two prior visits therefore reduce the equal-weight
arrival probability to **2/5**. The protected detector proof depends on
which contacts reach the reference.

These checks preserve the supplied twelve directions and the original
upper bound on the same protected code. They do not force those turns
from the centre rule, classify all histories on an enlarged apparatus,
establish the physical global gauge quotient or price the external driver.

From the repository root run

    m=model.candidate_laws.reciprocal_seam_v4.research.centre_gauge
    .venv/bin/python -B -W error -m "$m.study" --mounted
    .venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true --pyargs "$m.test_study"

Omit `--mounted` to run against the deposited archive alone.
