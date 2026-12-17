# Ten radial distances fixed by first receipts

**2b · The centre and all nine radii.** On the [ten named origins](../baryons/GUIDE.md)
each receiver independently picks seat 4, home **1557804352**, by its
unique earliest count in this sample. Subtract that count from the ten
on the same journal. All seven give

    4  3  2  1  0  1  2  3  4  5

These are exact **shortest enrolled contact counts**, even allowing
routes outside this sample. A fresh charged return experiment at seat 4
gives the same integers on the isolated guide.

[Calculation](ruler.py) · [Checks](test_ruler.py) · [Receiver views](README.md)
· [Guide registration](../baryons/guide.json)

## Why an outside route cannot shorten a radius

Use the [official first-delivery rule](../../research/holography/receivers/interface/README.md#from-the-recorded-rule-to-the-proof-premise).
By [holds_iff_walk_le and new_receipt_iff_graph_shell](../../../../../Lean/Geometry/ObserverReceiptShells.lean)
a reachable origin's first receipt at o has version tₒ equal to its
shortest walk length from o. The rule uses one step per mutual delivery
of the previous version. Thus for any path from i to j, concatenating
a shortest path to either end gives

    |tₒ(i) − tₒ(j)| ≤ d(i,j) ≤ length of that path.

This uses the full reachable component. It requires the indicated
receipts to have occurred, with no completeness assumption on the
intervening journals in our extract. The [admitted counts](frames.py)
at seat 4 are 4038, 4039, 4039, 4037, 7108, 7107, 7109 in order
C, A₀, A₁, A₂, B, B⁻, B⁺. For every j each lower bound from 4 is
|j−4|. Consecutive mutual contacts attain it.

The same test settles **29 of 45** unordered pairs using only these
bounds and the ten-home links. The two sides give 25. The 1–6
contact settles four more, from 0 or 1 to 5 or 6. Identical opening
counts at 0 and 8 yield a zero lower bound despite distinct homes.
A hypothetical unit shortcut 4–9 fails the receipt test.

## A charged pilot on the original four layers

**2a · Simulated follow-up.** Supply the [one-marker experiment](../echo/README.md)
with label 5 at seat 4, all other labels 1, zero internal fields and
fixed exterior. Isolate the consecutive links. Every primary comparison
has equal loads. Use fresh copies for each terminal question. At the
first outward opportunity the mirror reports the marker. Compare the
joint mirror and home hit with the change in home frequency caused by
asking the mirror and forgetting its answer. All misses count.

Count additional visits to the sender's **outgoing contact** from its
first service. This is write 4 for the left contact and 3 for the right.
In each direction an isolated one-link calibration gives one further
visit. On the full ten the intervening service gaps along a path are
between one and three writes. Each gap and its reverse sum to four.
The final edge is crossed again four writes later. For d edges the
first possible return thus comes 4d writes after that first service.

| Mirror seat | 0 | 1 | 2 | 3 | 5 | 6 | 7 | 8 | 9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Outward mark | 7 | 6 | 5 | 4 | 3 | 6 | 9 | 10 | 11 |
| Joint return and first change | 20 | 16 | 12 | 8 | 7 | 11 | 15 | 19 | 23 |

The leading path has 2d transfers. The marker must also stay once
before a left launch and once at an interior mirror. With g = π/4,
w² = g² + (8/108)² and p = (g sin(w)/w)², its joint probability is
p^(2d) times 1−p for each required stay. The detuning is half the
electric price change for a cut going between 0 and ±4. All nine
probabilities agree within 10⁻¹³ and exceed .000958. Home contrasts
exceed .0238 in magnitude at the first joint hit. The nearest left
contrast is negative. A threshold .01 on absolute contrast tolerates
.004 error per home rate, including earlier nulls. This last comparison
is checked separately because interference can cancel a home response.

**Controls.** Counting both sides from write 3 adds a spurious quarter
period on the left. The alternative isolated route 4–5–6–1–0 also
gives four visits, while 4–3–2–1–6–7–8–9 gives seven to a home at
radius five. Direct 1–6 gives one against five on 1–2–3–4–5–6.
The shortest contact interpretation uses a realizing route. These
readings do not identify a unique path, a physical length per contact,
a proper duration or a three-dimensional metric.

Use v5 job 20261216-v5-r13952-02, seed 2026120202, shot zero,
[manifest](../../cloud/receipts/level202-r13952/manifest.json) SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
From the repository root with project dependencies run

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.world
python -B -m "$p.ruler"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_ruler"
~~~
