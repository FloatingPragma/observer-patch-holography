# Can the angular reading cross after the controls stop?

**Yes. R recovers its uniform double and T reads the prepared angular column after an undriven exchange exposure.** Rotating the opening and target together changes the calculated recovery probability by a factor of 213 at exposure 64. When T accepts the whole angular line, the factor drops to 1.11 and the counting intervals overlap. The exchange work needed to open the contacts also changes.

[Full propagation and detector banks](weak_corridor.py) · [Integer proof of passage, cuts and controls](test_weak_corridor.py) · [Port selection before flight](WEAK_PORTS.md) · [Charged preparation and its clock](WEAK_SPLIT.md)

## A sharp field release

Use the [verified owners and contacts](WEAK_PORTS.md#which-slots-are-actually-open) of footprint 79044661257994 on fresh replicas of `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. R 1553752999 and T 1553752644 expose all twelve slots each. Between R port 0 and T port 8, expose a chain through the following relays.

| Relay | Entrance | Intermediate | Exit |
|---|---:|---:|---:|
| 1553752996 | 3 | 8 | 1 |
| 1553752664 | 2 | 10 | 0 |
| 1553752688 | 3 | 2 | 10 |

R port 8 also opens to 1553752998 port 10 and T port 2 to 1553752968 port 1. Require both leaf slots vacant before launch. The two upper stocks give probability 10/12 on the first flag and six colours give 6/12 on the second. The three interior relays are vacant. All charges outside these 35 slots stay fixed.

Keep the measured U,L,L column at R, the uniform D at T and the support charges of the [two-path transfer](WEAK_TRANSFER.md). Compare the original triple $(4,2,10)$ with the rotation to $(1,3,8)$ selected by the local reflection test. The internal opening price for either column is $5-\sqrt{10}/2$ above the loaded reference. For this release supply a sharp field in place of the earlier transverse vacuum. Freeze magnetic advance. The work to prepare that field and the switches belongs to the apparatus.

Write $E_R,E_T$ for the stationary gradients at the two placements, $w$ for the signed three-third write along the chain and $b=E_R+w-E_T$. Start at $E_R-b/2$. Successful material transfer leaves $E_T+b/2$. The circulation adds 1/8 at either end. Both prices are exactly **35/16**. Relative to the orientation R toward T and each centre toward its own leaf, the six initial readings in thirds are $(-69,-78,-12,-9,-99,-93)/28$.

## What evolves and what is counted

Open the sixty internal edges at R and T, the six internal relay edges and the six external links. Use simultaneous unit gain on the [matched neutral exchange calibration](WEAK_PAIR.md#preparation-and-clocks). The exposure is read at R with matched settings at T. No intervening steering, repair, selection, restoring pulse or clock readout acts on the moving words. The wait is a supplied exposure on these replicas.

Each link on the active tree has a unique net write for each terminal word. With $n_i$ the change in negative count downstream, its reading increases by $3n_i$. The two L and the D carry the three negatives. Exchanging a lower for D can exchange material without changing a field reading. With initial link numerators $a_i$ from the table above and transpositions $S_e$, propagate with
$$
 K=\sum_{72\ {\rm edges}}(I-S_e)/2,\qquad
 V=\sum_{i=1}^6(42n_i^2+a_i n_i)/168,\qquad H=K+V .
$$
The initial field constant is subtracted. The parked control retains the writes and sets the price gain to zero. There are $35\cdot34\binom{33}{2}=628320$ distinct words. Each D position is dynamical, including arrivals away from both ends.

On separate copies read the exchange price by choosing one of the 72 edges uniformly and reporting 72 on the odd output and zero otherwise. The field meter gives a bit of probability $(V+2)/4$ from the six readings. At the final relay cut T and its leaf read their combined negative count, subtract one for their original D and encode the result $n_4$ with probability $(n_4+1)/3$. In the replay subtract the stated origins 2 and 1 from the rescaled field and cut intervals respectively. All exits contribute.

| Triple | Opening exchange | Exchange at 64 | Field change at 64 | T and leaf excess at 64 |
|---|---:|---:|---:|---:|
| Original | 3.6556–3.6569 | 3.9696–3.9708 | −.3140 to −.3139 | .02490–.02496 |
| Rotated | 3.8626–3.8638 | 4.2034–4.2046 | −.3411 to −.3409 | .03620–.03626 |

Each final sum agrees with the opening exchange interval. Opening the contacts adds about .2374 or .4442 exchange units above the isolated price. With electric pricing parked, the rotated cut changes sign and reads −.28193 to −.28187. Thus T can lose negative charge on average while still recovering the complete column in some trials.

## What actually arrives?

Require D in its uniform mode back at R and all three singles at T. Test the original column in the agreed charts, then change just the target on fresh copies. Use the reflection fixing R ports 0 and 8 followed by inversion. This is a proper rotation. It changes $(4,2,10)$ to $(1,6,7)$ and $(1,3,8)$ to $(4,0,11)$. The lower line is odd under inversion. During release the R reflection commutes with the generator and fixes the final blank. Thus rotating both ends this way gives exactly the same probability as changing the target alone. The opening work is identical in this paired comparison. A third bank accepts any column on the entire four-dimensional lower line.

The following probabilities are **per billion prepared releases** at exposure 64 with electric pricing active. The figures in parentheses are simulated counts.

| Triple | Same column | Rotated target only | Any lower column |
|---|---:|---:|---:|
| Original | .015–.334 (11) | 3.14–4.98 (429) | 34.59–40.16 (4013) |
| Rotated | 20.84–25.21 (2469) | 12.88–16.36 (1565) | 37.14–42.91 (4298) |

The two same-column banks start with 107,566,200,854 and 107,566,789,832 prepared releases. The calculated probabilities in that column are .11054 and 23.58072 per billion. At exposure 32 the same banks on independent copies give zero and sixteen hits. The parked control at 64 gives 163 and 169,419 hits. The orientation sensitivity, the changed electric price and the opening work all enter an interpretation of these transfer rates. The measurements establish passage of the priced angular reading. They leave the rest mass and electron identification unresolved.

## Independent checks

**Nonzero passage.** Use the exact angular projector numerator from the [rotation calculation](WEAK_PORTS.md). Multiply the source and target by their nonzero common denominators, using uniform weight one for each D position. For sharp input $j$, the singles column is $(\sqrt{10}A+B)e_j$ where the projector is $(A+B/\sqrt{10})/3960$. The full matrix $168H$ has integer entries. Reduce modulo 1009 with $\sqrt{10}\mapsto162$. The overlap of its 45th power between these columns has residues **481 and 682**. A zero in the original ring would map to zero. The amplitudes therefore have a nonzero Taylor coefficient and cannot vanish identically in time. This test makes no assertion about the first nonzero order or a particular wait.

**Two computations at the stated waits.** The full replay retains all words. The second keeps the 276,096 normalized orbits under the two local reflections. Averaging at R on the incoming column and T at the detector preserves the transfer amplitude by the [two projection argument](WEAK_PORTS.md). In this basis a representative transition from orbit $i$ to $j$ contributes its original entry times $\sqrt{|i|/|j|}$. Keep the norms of the projected columns. Renormalizing would overstate success. This reduction applies to the complete recovery probabilities. Use the full calculation for unselected charge and work. Both replays agree on the reported probabilities, including the two other target tests.

At most 24 nontrivial exchanges touch any word. Hence $0\le K\le24I$ by row sums of absolute values and $-2\le V\le2$ by enumeration. Use a Chebyshev expansion on $[-2,26]$, omitting the common phase. For $z=14t$ and $k\ge2z+65$, $|J_k(z)|\le(z/2)^k/k!\le(e/4)^k$. Summing this tail and omitting coefficients below $10^{-18}$ costs less than $2\cdot10^{-15}$ in amplitude at these waits in exact arithmetic. Floating-point norm and energy checks are separate. The counting intervals condition on the computed probabilities.

Run `python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_corridor --verify-public`. Omit the option for local replay. Add `--compressed` for the separate orbit calculation. Seeds 79044661258069 and 79044661258070 use aggregate binomial sampling in blocks of $2^{59}$ with $2^{73}$ original starts per bank. Each triple lists preparation failures, accepted misses and hits. Use exact binomial limits with tail .01/8192 on each side for rare events. For a mean of range $D$ on $N$ accepted starts use radius $D(\sqrt{\log(8192/.01)/(2N)}+10^{-9})$. The union bound gives simultaneous counting coverage above 99% at the declared settings.
