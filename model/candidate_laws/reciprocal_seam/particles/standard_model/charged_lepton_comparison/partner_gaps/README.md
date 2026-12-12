# Do the charged and neutral partners have independent energy gaps?

**One common shift is the only possibility** if the same exact weak family is closed under both instruments and their difference in the partner frame is a constant plus single-position costs. This includes any quadratic field comparison on a fixed affine charge circuit with identical material interactions in both arms. It applies even if those interactions mix the labels and even if the instruments have different eigenbases before the test.

The result gives a practical cross-check. Identify a charged line by its phase, convert it to its neutral partner, let it evolve, undo the conversion and compare against every charged line. On this hypothesis the other charged lines have zero probability. The result concerns distinct charged eigenvalues, with the same preparation and detection map. It rules out this exact closed construction as a joint explanation of the [charged spectrum](https://pdg.lbl.gov/2026/tables/rpp2026-sum-leptons.pdf) and [neutrino flavour conversion](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-neutrino-mixing.pdf). It makes no identification of an individual label.

[Proof components](Gap.lean) · [Finite calculations](compare.py) · [All words, placements and controls](readings.json)

## Which observations enter

Take $2k+1$ weak positions. Label a charged reading by the set $S$ of its $k$ upper positions. Use the same order and phase convention on each copy. The charged weak-doublet comparison is $Lv=0$, where $L$ sums the amplitudes obtained by lowering one upper. It is a test of the *total* internal weak response. The neutral comparison flips every weak position and the probe. In this joint frame the [five-site probe](../defect_histories/README.md) and [seven-site probe](../independent_energy/SEVEN.md) implement this correspondence up to an overall sign on doublets. Includes and refusals of the comparison both count.

Let $V\subseteq\ker L$ be the proposed family of tags. Require the charged and neutral energy generators $H_c,H_n$ to preserve $V$. This means closure for the whole evolution of every superposition. A successful return on a selected cycle or conditioning away other outputs does not establish it. Assume that after the partner identification

$$
(Dv)_S=((H_n-H_c)v)_S=d(S)v_S,\qquad d(S)=b+\sum_{i\in S}a_i .
$$

This premise is independently testable. A common quadratic form $Q(E)=E^T A E$ on a fixed circuit has $E_n(S)=C-E_c(S)$, where $C$ is fixed and $E_c$ depends affinely on the upper indicators. Hence $Q(E_n)-Q(E_c)=Q(C)-2 C^T A E_c$ for symmetric $A$. The same result holds for a common affine background and for a fixed linear solution of the static field problem. Any identical exchange generator cancels in the difference. Its gains can vary from pair to pair. The premise need not hold for a different circuit per tag, conditional reactions or an unresolved dynamical field. Agreement of the diagonal means alone cannot establish a generator identity.

## Finite proof

Group positions with the same coefficient $a_i$. A group $G$ contains $m_G$ positions with value $a_G$.

1. Since $D$ preserves $V$, its spectral components do too. Indeed a polynomial taking the value one at a chosen diagonal value and zero at all other distinct values isolates its contribution. It suffices to study $v$ supported at one value $\lambda$.
2. For a fixed lowered word $R$, a contributing parent $R\cup\{i\}$ requires $a_i=\lambda-b-\sum_{r\in R}a_r$. All contributing parents come from a single group. Thus the lowering $L_G$ on each group annihilates $v$ separately. Components with different upper counts in that group stay separate after lowering.
3. On the part with $j$ uppers in $G$, let $R_G$ raise one lower. Counting diagonal terms and cancelling the two orders of each distinct exchange gives
$$
\|L_G v\|^2-\|R_G v\|^2=(2j-m_G)\|v\|^2.
$$
Every occupied part has $2j\le m_G$. The sum of the deficits $m_G-2j$ over all groups on any occupied word is exactly one.
4. Consequently exactly one group is odd, and every group has $j=\lfloor m_G/2\rfloor$. If there are several odd groups no nonzero such $V$ exists. Otherwise the only possible difference is
$$
\beta=b+\sum_G a_G \lfloor m_G/2\rfloor,\qquad H_n|_V=H_c|_V+\beta I .
$$

This also proves that if the two operators preserve the same exact family, their restrictions have a common eigenbasis. Assuming that common basis in advance would miss the test of mixing. The Lean file checks the finite isolation and scalar-action steps and the count implications. The incidence identity above follows by counting and is also checked by integer matrix products for every occupancy at group sizes 1 through 9. This is a necessary condition for simultaneous closure. An allowed value does not by itself prove closure under either full generator.

## Level 202 tests

The Collider checks the signed transpositions. The calculation restores the exterior work and compares the same copied probe and field convention on every word. A positive shift means greater work with the lower at the probe. The printed dimensions count pure weak directions confined to a single difference value. Additional energy terms may reduce the number of stationary directions.

| Probe | Positions | Only possible shift | Directions in the full weak kernel | Directions among the selected tags |
|---:|---:|---:|---:|---:|
| 1569393592 | 5 | 1/4 | 2 of 5 | 1 of 3 |
| 1569393240 | 5 | 1/12 | 1 of 5 | 1 of 3 |
| 1569393550 | 5 | −1/4 | 1 of 5 | 1 of 3 |
| 1569391609 | 7 | −1/12 | 14 of 14 | 6 of 6 |
| 1569391611 | 7 | 1/6 | 14 of 14 | 6 of 6 |

The five-position instruments have nonzero leakage. The seven-position apparatus admits the six stationary directions with the printed common shift. A family-specific charged-to-neutral splitting cannot be obtained by tuning common exchange gains on those closed tags. The five-record [bridge echo](../bridge_dressing/README.md) also returns the same phase difference for all three labels. That observation at one time is a weaker premise than continuous closure.

## Can the reader see a violation?

On the five-position reader use a different interaction during the neutral wait. Apply a phase of $\pi$ only when 02 and 34 are both odd. Then do the same on 01 and 24. With other dynamics parked, a middle input gives probabilities $(3/4,1/4,0)$ and then $(3/4,1/16,3/16)$ on the three tags, with zero loss. Each pair of disjoint odd flags selects a product of two singlets. The joint conditional phase is supplied and changes the neutral generator. This is a sensitivity control.

Even a diagonal difference can escape the conclusion if it is not affine. Use the two vectors $01-12+23-03$ and $02-04-24-13+14+34$ in the upper-pair basis. Both are pure weak and their supports are disjoint. A charge-arm difference of one on the first support and zero elsewhere preserves their span with distinct shifts. The sum of the differences on 01 and 23 is two, while on 02 and 13 it is zero. An affine difference would give equal sums. Here the unequal shifts are entered directly as an apparatus control.

## Reproduce

From the RER root with the Collider checkout beside it, run

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.particles.standard_model.charged_lepton_comparison.partner_gaps.compare ../large-defect-collider --verify
~~~

The release and both run manifest hashes are in the receipt. The [five-site replay](../defect_histories/README.md#replay) and [seven-site replay](../independent_energy/SEVEN.md#reproduce) also check the mounted archives.
