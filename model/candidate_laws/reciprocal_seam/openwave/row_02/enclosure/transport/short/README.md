# How few exchanges can return the field after one charged turn?

**Ten exchanges suffice and nine cannot.** The least peak field work among ten-exchange returns is 2/3. Allowing more exchanges lowers the minimum to 7/36. Both values include the starting 1/12.

Use the [twelve owners and the returned program](../readings.json) around 1553777120, release `20261203-electric-seams-v1`, Level 202 radius 7904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The contacts are archived. The words below are simulated preparations on the single hexagon and its six leaves. At each exchange and wait the two ends can compare the signed electric means. The change on any ring link over one free record gives the magnetic mean after that record by multiplying by three.

## Two controls

Index the ring from 0 to 5. Put a lower at 0, colours at 1, 5 and 6, and neutral uppers elsewhere. Start with −1 outward on the three contacts of 0 and zero on every other link and the face. Letters a through f exchange j with j+1 modulo six. Letters g through l exchange j with leaf j+6. A dot advances the field one record. Propagation is parked during each full exchange.

| Sequence | Exchanges | Waits | Peak |
|---|---:|---:|---:|
| `bab.ce.e..defe` | 10 | 4 | 2/3 |
| `bage.e.ed.d.dibadcia.a.af.f.fkdfcekc.c.cb.b.bgfe` | 36 | 12 | 7/36 |

Each returns all stock labels, including three distinct colours, and all field means. The lower completes one signed lap. Every ring seam records a cumulative +3 from the exchanges in the forward outward convention, corresponding to transport of −e. In the first word these writes sum to 6, 4, −1, 0, 9 between successive waits. The intermediate stocks need not form a screened star. This permission matters for the [screened comparison](../Return.lean).

An extra requirement that every individually tagged upper regain its original owner changes the shortest length to twelve. Append `dc` to the first word or `dkic` to the second. Only equal uppers exchange in these suffixes. Individual identities are an extra bookkeeping check.

## Why arbitrary waits are covered

Let S sum the six oriented electric means and B be the face mean. A free step gives

    S′ = (S+6B)/3,        B′ = (3B−S)/3.

Every successful exact return keeps S and B integral throughout. The first step that breaks integrality has S indivisible by three. Both resulting numerators are indivisible by three. Integer exchange increments cannot change that property over denominator three. Each further step multiplies the denominator by three with both numerators again indivisible by three. The readings can never return exactly to zero.

Each free step preserves (S−B)²+5B². With integer readings there are finitely many pairs at any fixed value. [The search](search.py) takes zero waits and every successive integer pair up to repetition or a forbidden step. The inverse step uses S = S′−2B′ and B = B′+S/3. This covers any finite wait. A repeated pair gives the same future possibilities because only the signed labels, fields and currents enter the test.

For charges q at the twelve sites set pᵢ = Σⱼ≤ᵢ(qⱼ+qⱼ₊₆). The outward sums give leaf-link readings −qᵢ₊₆ and ring readings pᵢ + (S−Σp)/6. Substitution in the conserved field quadratic gives

    216 W = 6 Σᵢ(pᵢ² + qᵢ₊₆²) − (Σᵢpᵢ)² + (S−B)² + 5B².

## Two finite bounds

Track J, the sum of ring increments from exchanges, and K, the signed number of ring edges traversed by the lower. Search from (J,K) = (0,0) forwards and (18,6) backwards. Keep the least peak for each combination of labels, S, B, J and K. The two searches have 1, 7, 27, 107, 420 and 1675 entries each at depths zero through five, grouping equal charges. Matching the middle of each length gives no intersection through nine exchanges. At ten there are eight common entries and the least combined peak is 144/216. With all twelve tags distinct there is no match through ten, and an odd number of transpositions cannot restore a permutation.

For the peak bound allow any length. Below 42/216 the search reaches 1482 combinations of charge labels, S and B. Assign zero to the initial combination. Along every outgoing edge add the change in J−6K. The checker verifies consistent values on every revisit. Thus every return has J−6K = 0 under that ceiling. The desired return requires −18. The second word attains the threshold. Peak work is checked between sequential bookings. Extra controls, simultaneous writes, other apertures, approximate returns and material energy lie outside the bound.

From RER run the search and the [independent signed-link replay](test_short.py).

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport.short
python3 -B -m "$m.search"
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_short"
~~~
