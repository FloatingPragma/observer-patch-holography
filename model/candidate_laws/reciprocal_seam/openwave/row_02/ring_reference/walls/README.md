# Can a boundary between two charge patterns be the electron?

**The observers find a unit of charge at each boundary.** Keeping one positive boundary in place and moving the negative one through three positions gives the same stationary field cost, 27/704. Four boundaries can cost exactly that much too. The equality has a local explanation in the response between pairs of openings.

[All 16 words](readings.json) · [Acquisition and calculation](measure.py) · [Independent loop projection](test_walls.py) · [Two independent releases](../copies/README.md)

## Find the boundaries without picking an origin

Use the enrolled links around Level 202 footprint 79044661257994, release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Add 1553752000 to each address. Read across each row and continue round the circle.

| Double | Vacancy | First colour | Second | Third |
|---|---|---|---|---|
| 664 | 688 | 644 | 968 | 971 |
| 970 | 973 | 965 | 1010 | 1011 |
| 1009 | 1020 | 1014 | 1015 | 1013 |
| 1021 | 1018 | 997 | 999 | 996 |

Keep 970–1017–1019–1018 and 997–1005–1002–1013 with upper singles at the four intermediate addresses. These 26 links are exactly the enrolled links among the 24 owners. Park the exterior. The archive has the double and vacancy only at the first opening. The stocks above, field preparation and boundary are supplied on replicas. We chose this layout after inspecting equal-cost cases on local 20-cycles with short extra paths. The three equal prices are exploratory.

Ordinary repair opens just the four marked pairs. Write 1 for the lower moving and 0 for staying. Each four-bit word has probability 1/16 including the private coin alternatives. Subsequent ordinary material comparisons are quiet.

Start at **each** of the 20 owners in turn. Sum all outward readings around that owner and the next four, including bypass edges that cross the cut. The result in thirds is zero except for windows starting at the second member of a pair. Such a window encloses three colours and two weak singles. It reads 3 times the next bit minus 3 times the current bit. Thus observers can locate both signs without choosing a partition first. The other four offsets miss them. A net charge on this five-owner cut need not persist under a change of the cut.

## What sets the price?

For each word use the stationary electric field with the measured outward sums and zero circulation, with common c5 background. This is the gradient part of the opening field. No relaxation is assumed. On separate static preparations record the four oriented electric means pᵢ in thirds, from original double towards original vacancy. Subtract the 0000 preparation by summing xᵢ(pᵢ + pᵢ⁰)/12 over the four contacts, where xᵢ is the bit. To see why, the strict write is 3xᵢ on each opening. Its gradient part gives the stationary change. The sum of the two stationary fields is itself a gradient, so its inner product with the change discards all circulation. Divide by 36 in the [c4 work convention](../../../../SPEC.md#declared-construction). Absolute error below 0.001 thirds on each mean separates all distinct prices here. These are exact predictions for matched copies.

| Word | Positive windows start at | Negative windows start at | Excess |
|---|---|---|---:|
| 0000 or 1111 | none | none | 0 |
| 0010 | 973 | 1020 | 27/704 |
| 0011 | 973 | 1018 | 27/704 |
| 1011 | 973 | 688 | 27/704 |
| 1010 | 973, 1018 | 688, 1020 | 27/704 |
| 1000 | 1018 | 688 | 1/88 |

An independent calculation removes the three loop circulations from each contact write. For each pair of **different** bits add its price, counting each pair once. In order 12, 13, 14, 23, 24, 34 the prices are (20, 20, 0, 71, 44, 44)/3520. When bits 2 and 3 differ, bit 1 differs from exactly one of them and bit 4 also differs from exactly one. The sum is always (71+20+44)/3520. This explains the constant cost including the four-boundary control. No two positive two-boundary prices in the complete table add to either four-boundary price. This compact comparison makes no large-distance claim.

There is an independent identity check. In the [dual code of the particle paper](../../../../../../../paper/tex_fragments/DEFECT_PARTICLE_CLASSES.tex) each charged window has hypercharge 3(1/3)+2(−1/2) = 0. Its two equal weak labels give third component +1 or −1 and an even weak centre sign. The negative single has hypercharge −1/2 and the weak determinant −1. The window differs from both in this additive current dictionary. These are representation predictions. Identifying an effective electron through a different dressed current would require measuring that current.

From RER with the mounted archive and adjacent Collider, run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.ring_reference.walls
python3 -B -W error -m "$m.measure" ../large-defect-collider --verify
python3 -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true --pyargs "$m.test_walls"
~~~
