# Is the price of delivering a signal part of its source?

**2a · The observers can separate the two costs.** At the same homes,
with the same numbers of visits to every link and the same final
reports, a change in the active fraction can raise the whole exchange
price by $2k$ or leave it fixed. The change during the two exposures
is always $2k$. Here $k=\pi/4$ in the registered exchange units.

[Plan](ROUTE_PLAN.md) · [Simulation](route_price.py) ·
[Stopped reports](route_price.json) · [Independent check](test_route_price.py) ·
[Minimality and coherent inputs](route_coherence.md)

## The smallest change tested

Use the [same eight homes and neutral inputs](ENCLOSING.md) in
Level 202 v5 World fork 204, job `20261216-v5-r13952-02` shot zero,
manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
These are new simulated interventions. Use the original
[54-visit words](../../research/holography/common/settled/scatter/RADII.md)
and count completed visits in each supplied word. Before each
insertion, the labels D, B and blank mean the transported DB odd,
AC odd and XZ even preparations respectively.

Four visits on CX restore the entire one-marker signal up to a
common electric phase. Their excess cost is eight times the CX odd
probability in units of $k$. That probability stays fixed through
the block. The following prefix lengths count **original** visits.

| Position | Centre | Plus | Four-visit extra costs for D, B, blank |
|---|---:|---:|---:|
| I | 7 | 20 | 1, 1, 2 |
| II | 29 | 6 | 0, 0, 2 |

The initial transport prices are $(17,17,5)k$. Place two blocks at
I and five at II. This gives $(19,19,19)k$ before the exposures.
Place all seven at II instead. The prices become $(17,17,19)k$.
The exposures add $(2,2,0)k$ to **both**. Each schedule has 82
transport visits and two exposure appointments with two disjoint
contacts apiece. The electric term $2/108$ per appointment cancels
between labels and schedules. No distant clock is required.

The [coherence check](route_coherence.md) proves seven blocks are
minimal for a flat combined price on these diagonal inputs among
single-edge four-turn insertions at the original prefixes. A
different pair of two-block programs changes the cost operator by
the full exposure on **every** coherent input. Diagonal equality
alone does not extend to superpositions.

## How to read the price

On separate launches stop just before each contact. The other six
homes first check for vacancy. A failure contributes zero. Swap the
remaining two alternatives to A and C by full turns, preserving their
relative phase, and ask the X question. For every contact the pulled
back odd effect is the excess exchange generator divided by $2k$.
The test compares each observed effect with independent dyadic
propagation. No observer is asked to measure the generator itself.

Use $2^{22}$ offers for each of 86 contacts on each of three labels
in each of four schedules. The record gives appointment, edge and the
three counts (elsewhere, even, odd) per label. On a parallel pair of
contacts both questions use the same incoming appointment on separate
copies. Sum twice the odd frequencies in each window. Subtract the
blank price from the mean of D and B for the loading slope in units
of $k$.

| Route | Cost held fixed | Transport | Exposures | Combined |
|---|---|---:|---:|---:|
| Centre | Transport | .00289 | 2.00056 | 2.00345 |
| Plus | Transport | −.00189 | 1.99915 | 1.99726 |
| Centre | Combined | −2.00117 | 2.00007 | −.00110 |
| Plus | Combined | −2.00685 | 2.00034 | −.00651 |

For the 36 label prices, Hoeffding on at most $86\cdot2^{22}$
independent binary trials per price and a union bound give error
below .03051 per price and .06102 per displayed slope except with
probability $10^{-8}$. This includes rounding of the dyadic
probabilities. The numerical banks use aggregate sampling. No reset,
encoding, terminal recovery or measurement cost enters these windows.

## A geometric control on the same source

A [stronger control](link_prices.md) keeps the mean combined price
on each individual link fixed while changing the measured odd rate.

**2b.** The [three-aperture entropy](ENCLOSING.md) sees identical
predictions because the two deliveries differ by complete identity
blocks with identical common phase. This statement follows by exact
composition, without counting the original entropy trials as new
observations. A geometric response to the interval alone should
agree on the two schedules. A response proportional to the combined
loading price should vanish on the second. Detecting either requires
an independently calibrated geometric comparison on both schedules.
These prices measure exchange action. Converting either to gravitating
energy would require the physical clock, the work convention and
evidence that omitted parts of the apparatus do not supply the effect.

```sh
m=model.candidate_laws.reciprocal_seam_v5.openwave.row_26
d=model/candidate_laws/reciprocal_seam_v5/openwave/row_26
.venv/bin/python -B -W error -m "$m.route_price"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true "$d/test_route_price.py" "$d/test_route_coherence.py"
```
