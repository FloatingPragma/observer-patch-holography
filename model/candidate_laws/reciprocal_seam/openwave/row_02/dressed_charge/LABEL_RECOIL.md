# Can motion distinguish the registered labels?

**On direct delivery the three labels give exactly the same work and current response.** Waiting for the field changes both readings. Restricting to copies with the original label changes them again. Neither operation separates the three inputs. Routing just one arm through the three-cycle makes the current distinguish them, with the sign set by the route.

[Calculation and counts](label_recoil.py) · [Independent field and count checks](test_label_recoil.py) · [Passive comparison](LABEL_CLOCK.md) · [Signed registration](../../row_11/echo/registration/README.md) · [Work meter](../../row_11/echo/HAND.md)

## Two sets of three receivers

Use Level 202 footprint 79044096602096 on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The source offsets 1365534112, 1365534656 and 1365534032 pair with 1365534480, 1365534560 and 1365534160. Verify the three disjoint delivery exchanges and their inverses on all six complete words. A sharp negative single on one member moves to the other, paying the signed field increment. The disjoint exchange operator $T$ swaps the two groups without changing the pair index $j$. For one occupied pair the odd delivery projector $(I-T)/2$ is the sum of the three bond costs at unit gain.

Use the same random sharp source, electric translations, c5 opening and two signed reader pilots as in the [label clock](LABEL_CLOCK.md). After the first output supply an equal coherent split between staying and delivering. Retain the output as a record. In the control only, cycle the delivered branch once forward or back before the wait. Keep both faces active for $n$ equal record counts on the participating clocks. Leave all positions unread. Imprint a relative phase $\theta$ on the receiving group and compare the two arms. Apply either the exchange sign test or its quarter-turn quadrature. Transfer both measured outputs to the receiving station while keeping their signs, then apply the second registered reader. This needs supplied coherent control and phase compensation. No archived run contains these sign counts.

With exchange exposure in the unit of the [neutral hand](RELEASE.md), the exchange sign $S$ gives energy $(1-S)/2$. For the quadrature use phase $\theta-\pi/2$ and divide the signed mean by two to obtain the initial velocity of the receiving population under the same exchange. This follows by commuting the population with $(I-T)/2$. The electric diagonal has zero commutator and its expectation is unchanged by the imprint. No physical distance or momentum per phase is assumed.

## A result for arbitrary field memory

In the matched frame let $a_j,b_j$ be the normalized residual field vectors on the source and receiving word of pair $j$. A common purification includes unread references. The only required feature of the wait is that it preserve each sharp word. Use $\omega=e^{2\pi i/3}$ and the recorded three-cycle convention. For direct delivery and input tag $k$, the joint probability of sign $\sigma$ and final tag $l$ is
$$
p_{\sigma,kl}(\theta)=\frac{1}{36}
\left\|\sum_{j=0}^2\omega^{(l-k)j}
     (a_j+\sigma e^{i\theta}b_j)\right\|^2 .
$$
Each tag overlap gives a factor $1/\sqrt3$. The split and sign test each give $1/\sqrt2$. This formula follows by adding amplitudes **before** tracing the field. Only $l-k$ occurs. Thus every joint response summed over the final tag, or selected by the change of tag, is independent of the input label. Conditioning requires nonzero probability. A different field state at each address is allowed. A tag-dependent controller or coherent mixing of positions during the wait would require another test.

Put $V=\sum_j\langle a_j|b_j\rangle/3$. For all final tags the sign mean is $\operatorname{Re}(e^{i\theta}V)$. For retained tags only, replace $V$ by
$2\langle\sum a_j|\sum b_j\rangle/(\|\sum a_j\|^2+\|\sum b_j\|^2)$.
Using opposite imprints of magnitude $\alpha=\pi/3$, the even work increment is $(1-\cos\alpha)\operatorname{Re}V/2$. The velocity difference divided by $2\sin\alpha$ is $\operatorname{Re}V/2$.

| Free comparisons | Fraction retaining label | Work, all | Work, retained | Inverse response, all |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 1 | 0.250000 | 0.250000 | 0.500000 |
| 1 | 0.955564 | 0.247128 | 0.248328 | 0.494257 |
| 3 | 0.822878 | 0.238725 | 0.243394 | 0.477451 |
| 36 | 0.168198 | 0.165353 | 0.226888 | 0.330706 |

These expectations use the two-face field overlaps. At zero wait the one-arm cycle changes $V$ to $\omega^{\pm k}$. The three initial currents are then $0,\sqrt3/4,-\sqrt3/4$ in the forward convention. Reversal interchanges the last two. The same apparatus can distinguish the labels through the chosen route.

## Count inversion and interpretation

Calibrate each station from its bypass counts. Keep the two signs as separate tables of first and second ports. If the calibrated response matrices are $P,Q$, a table $J$ gives $3P^{-T}JQ^{-1}$ for that sign. Sum a row for all outcomes or take its diagonal entry for retention. Infer the conditional sign by dividing by the retention rate only after resolving it.

Each bypass or joint table uses $2^{25}$ simulated trials. With 330 bounded scores let $\epsilon=\sqrt{\log(66000)/(2\cdot2^{25})}+10^{-10}$. Check the cable order against both pilot errors. Each three-outcome pilot row has variation distance at most $\epsilon$ when every entry is within $\epsilon$. Coupling costs at most $2\epsilon$ for the pair. Condition on the pilot estimates, use fresh counts and add one further $\epsilon$ for each score. Multiply by the full score range. The resulting simultaneous coverage is at least 99%. The [tests](test_label_recoil.py) compare both routes with the complete classifier, including the discarded-label rates. The [replay](README.md#reproduction) prints each pair of estimate and radius for all outcomes followed by retained outcomes.

At zero wait a common nonzero mechanical impulse from rest on a common positive relativistic shell would give the same mass for all three labels from their equal positive gains. The phase imprint alone does not establish that premise. Nor does the equal movement response exclude an internal energy offset. These readings cannot pick the lightest charged lepton.
