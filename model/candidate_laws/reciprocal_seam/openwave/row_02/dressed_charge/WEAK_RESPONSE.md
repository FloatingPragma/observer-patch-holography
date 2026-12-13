# Does the moving spin preparation recoil as one excess load and one negative charge?

**A single rigid contribution with unchanged background fails.** On the same release that [transmits the spin comparison](WEAK_POLARIZATION.md), observers give a combined push that would cancel on an object carrying one additional load with one additional negative charge. They still measure a work curvature of .08577 to .08590 neutral exchange units. Conjugating the preparation changes this reading even though all starting stock probabilities and the entire opening price distribution agree.

[Phase and current counters](weak_response.py) · [Independent derivatives and all moving entries](test_weak_response.py) · [Ordinary charge echo](../charge_echo/README.md) · [Controlled six-contact scale](WEAK_COAST.md)

## Two readings at the same four cuts

Use fresh copies of the three-contact apparatus on `20261203-electric-seams-v1/level202-r7904`, booking 79044661257994, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. R 1553752999 and T 1553752644 keep the [same contacts and sharp field](WEAK_POLARIZATION.md#which-observer-keeps-which-record). The three relays in order are 1553752996, 1553752664 and 1553752688. Keep the whole release, including every missed arrival. No selection is made on the remote spin, the retained reference or any final stock.

For each of the four main links, the downstream observers count changes since launch, including the two T leaves. Let $Q$ sum their excess negatives and $N$ their excess loads. The same Q is the sum of the four forward electric changes divided by three. Count U as load one with no negative, L as one with one negative and D as two with one negative. Every launch has $(Q,N)=(0,0)$. Every complete arrival has $(4,4)$. During passage each elementary transfer changes these sums by one of
$$
 d=(1,0),(0,1),(1,1),(1,2)
$$
or its reverse. Other exchanges leave both fixed. Even the $(1,1)$ record admits both L against vacancy and D against U.

Use either the launch of the [spin comparison](WEAK_POLARIZATION.md#how-to-use-charge-probes-alone-at-t) or its complex conjugate in the stock and reference basis. R can prepare the latter by starting with the opposite Z sign and reversing the controlled X phase. Real symmetric operators have identical means on the two preparations. In particular the entire initial price law of the real open generator agrees, as do the two initial charge and load records. At release the simultaneous exchanges are booked. Bernhard's ordinary echo uses quiet repairs on a single and gives no such motion. The two experiments differ in their applied operations.

## Price and current from separate observers' records

Wait 1, 8 or 38 matched exchange exposures. Apply a phase $e^{i(qQ+sN)}$ by coherent local readings, phase and reversal. The angle pair $p=(q,s)$ is a control. No physical momentum calibration is assumed. The electric price is unchanged at that instant. Measure the odd sign of a uniformly chosen one of the four complete link exchanges. The other exchanges commute with the phase. Four times the odd fraction gives the link price $B(p)$ in neutral exchange units. Its difference from $B(0)$ gives the added work.

For each $d$, pair the words $i,j$ related by the corresponding swap so the coordinate increases by $d$. Write $z_d$ for the sum of $\bar a_i a_j$ over these pairs and both reference columns. Then
$$
 B(p)=B_*-\sum_d\Re(z_d e^{ip\cdot d}),\quad
 J(p)=\sum_d d\,\Im(z_d e^{ip\cdot d}),\quad
 K=\nabla^2 B(0)=\sum_d dd^\top\Re z_d .
$$
The first formula follows from $|a_i-e^{ip\cdot d}a_j|^2/2$. Differentiation gives the two instantaneous rates of the excess coordinates under continued release, equivalently $i[H,(Q,N)]$. Use $q=2\pi j/3$ and $s=2\pi k/5$ for all fifteen pairs. The eight signed frequencies are distinct and nonzero on this grid, so $z_d=-2\langle e^{-ip\cdot d}B(p)\rangle$.

At the separate setting $(.37,-.29)$ use a fresh random link. Apply $(I+iS)/\sqrt2$ and read the two facing stocks. Score the output at the upper member of the pair as $+d$ and the other as $-d$, with zero for identical stocks. The difference of the two squared amplitudes is twice the incoming imaginary product. Twice the mean score therefore measures $J$. To sample a binary sign with this mean, randomize proportionally to the score divided by its maximum, one for Q and two for N. This instrument requires no price fit.

## Which response is excluded?

A contribution depending only on $q+s$ has zero curvature along $(1,-1)$. This holds for arbitrary dispersion and mixtures. With a fixed additive background, the difference between the two preparations still has zero curvature along this direction. The result below contradicts that equality. Each row gives the measured $K_{QQ}+K_{NN}-2K_{QN}$, obtained directly from the three modes with unequal steps.

| Exposure | Price | Original | Conjugate |
|---:|---|---:|---:|
| 1 | Active | .02399 to .02412 | .02399 to .02412 |
| 8 | Active | .05614 to .05627 | .05779 to .05792 |
| 38 | Active | .08577 to .08590 | .08508 to .08521 |
| 38 | Parked | .15635 to .15648 | .15168 to .15181 |

At 38 on the original release, the matched $(1,1)$ component of curvature is .03487 to .03492, the charge-only component .00139 to .00144 and the double step .01168 to .01173. The load-only component gives .07269 to .07274. The inferred current pair at the held setting is .01294 to .01307 and −.00763 to −.00746. The separate current readings give .01299 to .01302 and −.00757 to −.00752. All twelve pairs of held-out comparisons overlap their predictions, including the control with electric pricing parked. The positive matched component includes the effect of this apparatus. Inverting it would not give an electron mass.

This excludes an unchanged additive response plus an arbitrary rigid excess on these preparations and cuts. An orientation-dependent response of the surrounding stocks remains possible. This test also leaves open the response conditioned on arrival and a collective detector with a different spatial calibration.

## Replay

Run `python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_response` and repeat with `--park`. Seeds 79044661258112 and 79044661258113 use aggregate binomial draws of $2^{40}$ prepared copies per setting. The waits were selected after an exploratory calculation. Use the same [spectral bound](WEAK_POLARIZATION.md#reproduction-and-precision) on all 792,540 words, retaining the 504,280 rows incident to the 326,060 moving pairs only when accumulating the final detector values. Omitted coefficients below $10^{-18}$ cost less than $10^{-15}$ in amplitude in exact arithmetic.

Set $\epsilon=\sqrt{\log(8192/.01)/(2\cdot2^{40})}+10^{-10}$. A union bound covers all binary proportions simultaneously above 99% conditional on the computed probabilities. Each real or imaginary Fourier component has error at most $8\epsilon$. The same bound holds after multiplying by any fixed unit phase and taking the imaginary part. Sum with absolute weights for the current and curvature intervals. The direct binary current errors are $4\epsilon$ and $8\epsilon$. The [tests](test_weak_response.py) check every nonzero crossing against the sparse generator, differentiate the work and current independently, and include a rigid positive control.
