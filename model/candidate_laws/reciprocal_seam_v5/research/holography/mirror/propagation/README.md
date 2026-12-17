# A wave equation at the contacts of a v5 guide

**2a · The measured comparison.** Observer 0 can calibrate a local rule which predicts the signed response at other Level 202 receivers. Hide whole stretches of the records at those receivers. Supply the fields entering from the sides and one initial return. All 320 hidden complex comparisons agree, with largest discrepancy $4.93\times10^{-7}$. Delaying both neighbours by a return fails all 320. This uses no fitted global evolution matrix or interior position labels.

**The field limit.** The exact rule gives a linear cone about a nonzero carrier. The speed tends to $\sqrt2$ guide spacings per complete return. There is a gapless difference frequency and a controlled one-dimensional wave limit on this sector. The lowest principal branch near zero wave number remains quadratic. The return rate per recorded write depends on the guide calendar.

[Counts and provenance](bank.json) · [Prediction](result.json) · [Two-neutral check](two.json) · [Law](../../../../SPEC.md#release-and-detection) · [Related v4 carrier comparison](../../../../../reciprocal_seam_v4/research/carrier_motion/cut_carrier.md)

## One local rule from occupations

Use the world-mode reference bank on v5 campaign `20261216-v5-r13952-02`, Level 202 manifest SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. The contacts and their priority are registered. The bank contains simulated follow-ups on fresh neutral guides, zero links and fixed exterior, with separate matched preparations. The original home journal does not contain these phases.

For each end prepare $x$, its normalized projection perpendicular to the uniform one-stock reference $u$. On independent copies launch $(u+s x)/\sqrt2$, $s=1,i,-1,-i$. Read one terminal occupancy. From frequencies at station $j$ and return $n$ form
$$
 W_j(n)=\tfrac{\sqrt N}2[p_1-p_{-1}-i(p_i-p_{-i})].
$$
The uniform reference is fixed by every swap. Thus the mean is the propagated signed endpoint contrast. The four preparations and phase convention are supplied. The reader needs only the differences of the two pairs of counts, detector order and local calendar. It takes no intervening readings.

For any interior triple with three exposed left outputs, or three exposed right outputs, the rule is
$$
 W_j(n)= b [W_{j-1}(n-d_-)+W_{j+1}(n-d_+)]+c W_j(n-1).
$$
An output is exposed if its contact was that station's last of the return. The neighbour's output needed at that contact comes from return $n$ if its contact was earlier, and $n-1$ otherwise. These are $d=0,1$. This selection gives ten triples on L202-1, 3, 4 and 6. L202-2 and 5 have none with three exposed outputs of one orientation. No unobserved intermediate sample enters.

Fit both complex coefficients only at station 1597151118 (observer 0) on L202-1, first-end launch, returns 4–17 with 3 for initialization. Its earlier neighbour is 1597151106, the other is 1597151119. The fit gives
$$
 b=0.50000005+0.49999995i,\qquad c=0.000000002-1.00000001i
$$
within joint radius $1.04\times10^{-5}$ of the underlying coefficients under the model and sampling assumptions below. The predicted exchange values are $(1+i)/2,-i$.

Hide returns 176 through 191 at every eligible centre on each of the four paths, for **both** endpoint launches. Use 175 to initialize. At each step the measured input from another hidden centre is replaced by its prediction, including within the same return. The exact calendar makes these dependencies triangular. The controls use the same fit and side readings but both neighbours at $n-1$. These are withheld data in an existing simulation whose full bank had other uses. The holdout tests spatial transfer with supplied boundary traces. It does not forecast the traces.

### Sampling bounds

Each multinomial setting has $M=2^{48}$ trials. For $B=3472$ scalar frequencies use $\delta=\sqrt{\log(2B/.001)/(2M)}+10^{-10}$ and $\epsilon_N=\sqrt{2N}\delta$ per complex reading. The union bound needs independence across copies within a setting. With $|b|,|c|\le1$ the calibration error is bounded by $r=4\sqrt{14}\epsilon_7/\sigma_{\min}(X)+10^{-10}$, since inserting the true coefficients in each measured regression row has residual at most $4\epsilon_7$. Here the measured minimum singular value is 0.90932. On another guide the fitted one-step residual is bounded by $4\epsilon_N+\sqrt5 r(1+\epsilon_N)$ plus $10^{-9}$ numerical margin. Apply the absolute row sums of the inverse triangular system to this last bound. Sampling risk is at most .001 conditional on the preparations, clock and specified rule. The wrong-delay comparison uses its own inverse. Floating point and calibration systematics have no independent interval certificate.

## Why a cone appears

Each neutral contact on the one-stock sector has stay and exchange amplitudes $a=(1-i)/2$ and $b=(1+i)/2$. Label edges $j$. Give the $n$th appearance of edge $j$ index $\tau=2n+h_j$, where $h_0=0$ and $h_{j+1}-h_j$ is $+1$ if edge $j$ precedes $j+1$, otherwise $-1$. Then the input from either adjacent contact is at $\tau-1$. This reindexes the two alternating contacts at an interior station. It is not an elapsed-time assignment.

Write $u_j,v_j$ for the left and right outputs of edge $j$. At the next index the new pair is
$$
 (u_j',v_j')=(a v_{j-1}+b u_{j+1}, b v_{j-1}+a u_{j+1}).
$$
Eliminating the other component gives either output $w$ the relation
$$
 w_j(\tau+2)=b[w_{j-1}(\tau+1)+w_{j+1}(\tau+1)]-i w_j(\tau),
$$
since $a^2-b^2=-i$. This proves the local prediction for every such priority list. With $g_j(\tau)=i^{-j}e^{i\pi\tau/4}w_j(\tau)$ the centered time difference equals $(g_{j-1}-g_{j+1})/\sqrt2$ at the middle index. Applying it twice gives the exact interior equation
$$
 g_j(\tau+2)-2g_j(\tau)+g_j(\tau-2)
 =\tfrac12[g_{j-2}(\tau)-2g_j(\tau)+g_{j+2}(\tau)].
$$
The two temporal increments on the left each correspond to one return. The first-order relation still constrains the data. This proves a field equation for the contrasts, without assuming two arbitrary Cauchy data per station.

The world-mode path identity $\sin\omega=\sin^2 k$ gives the same result. In the alternating comparison frame, even and odd full matchings $R,S$ give $U=-i(I+iS)(I+iR)/2$ and $(U^*-U)/(2i)=(2I-SR-RS)/4$. The permutation $SR$ is one cycle. Disjoint contacts commute and moving the initial contact to the end conjugates the step, so the alternating frame preserves the phases. On a line any ordering reduces to that frame by these moves. Indeed the required counts of moves $m_j$ solve $m_j-m_{j+1}=[j\text{ precedes }j+1]-[j\text{ even}]$, with minimum zero. A blocked edge with remaining moves has a blocking earlier neighbour with remaining moves. Follow these to a movable edge and decrement its count.

For $k=\pi/2-p$, the pair $\omega=\pi/2\pm\Omega$ satisfies
$$
 \Omega=2\arcsin(\sin |p|/\sqrt2),\qquad
 0\le\sqrt2 |p|-\Omega\le\sqrt2 |p|^3/6\quad (|p|\le\pi/2).
$$
The upper speed follows by differentiation. The error bound follows from $\arcsin y\ge y$ and $\sin |p|\ge |p|-|p|^3/6$. For either branch with $p=\eta q$, $|q|\le K$, at $n\eta\le T$ the error of the linear phase multiplier in norm is at most $\sqrt2 T K^3\eta^2/6$. Thus band-limited envelopes converge to unitary transport in the two senses, or the corresponding wave comparison. This requires a sequence of longer guides resolving the band, with boundary conditions retained or the observation kept away from the ends. The group slopes on the two folded branches have opposite signs. Their separation $2\Omega$ survives an arbitrary common sector price.

The sharp world-mode bank independently resolves the corresponding beat after a recorded primary and fresh releases, using pooled occupations and no phase reference. The attribution uses the calibrated frequencies and the published visibility test. On these finite paths each difference comes from exactly one ordered pair. All 16 panels per length retained it.

| Stations | Mode pair | Beat per return | Beat divided by unfolded separation $2p$ |
|---:|---:|---:|---:|
| 7 | 3, 4 | 0.63201064 | 1.408227 |
| 14 | 6, 8 | 0.63201064 | 1.408227 |
| 21 | 10, 11 | 0.21146711 | 1.413554 |

The first two sample the same detuning. The exact 14-site carrier at $\pi/2$ need not itself be visible. The two resolved detunings check the assignment. The shrinking-gap assertion comes from the law and refinement, beyond these finitely many readings.

## Exact transport on hard-core preparations

Let $A$ be a set of $m$ distinct occupied sites with $1\le m<N$. The normalized uniform preparation $G_m$ is fixed. For any zero-sum unit contrast $x$ take
$$
 (J_m x)_A=\binom{N-2}{m-1}^{-1/2}\sum_{j\in A}x_j.
$$
The incidence matrix has Gram diagonal $\binom{N-1}{m-1}$ and off-diagonal $\binom{N-2}{m-2}$. Thus $J_m$ is isometric on zero-sum contrasts. Permuting sites intertwines it with permuting subsets, so **every** registered neutral exchange transports this contrast exactly as on one stock, including contacts between two occupied sites. For propagated $x$ the occupancy $n_j$ has
$$
 \langle G_m|n_j|J_m x\rangle=\sqrt{\frac{m(N-m)}{N(N-1)}}x_j,\qquad
 \langle J_m x|n_j|J_m x\rangle=\frac{m-1+(N-2m)|x_j|^2}{N-2}.
$$
The first follows from the Gram entries. The second follows by summing squared subset amplitudes over sets containing $j$, using $\sum_{k\ne j}x_k=-x_j$. The first is read by the four relative phases. The second needs only terminal occupation on the prepared contrast. It sees the same two-mode beat wherever the modal product is nonzero except at half filling, where it is exactly $1/2$ even as the signed reference contrast moves.

[Two-stock verification](two.py) takes the held predictions at 191, applies the second formula, then checks all twenty probabilities directly on the full registered two-stock sector. Largest absolute error is $1.09\times10^{-7}$ or less. This is an independent law calculation with **no two-stock shots**. The coherent subset sums are supplied. Primary tapes which distinguish those alternatives invalidate this preparation. Other two-stock sectors need not have the same dispersion.

**2b · Physical scope.** The speed is in path steps per complete return. In the matched schedule its value per continuing write is divided by the registered period including waits. A growing period can remove any finite limiting speed in those units. Interpreting the reindexed field as local in a common spacetime requires an independent alignment of clocks and material ranges, especially when the shifts $h_j$ grow with path length. Neither a rotation-invariant continuum, a vacuum mass gap, a second angular coordinate nor the ordered plane scalar algebra follows from this guide test.

## Replay

Use Python with NumPy and the research repository dependencies. The [retained differences](bank.json) suffice. [Extraction](bank.py) can additionally be checked by passing the original world-mode spectroscopy directory containing the four JSON files named by the hashes. From the repository root,

```sh
pkg=model.candidate_laws.reciprocal_seam_v5.research.holography.mirror.propagation
python -B -m "$pkg.cone" --check
python -B -m "$pkg.two" --check
python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true \
  model/candidate_laws/reciprocal_seam_v5/research/holography/mirror/propagation
# Optional source comparison
python -B -m "$pkg.bank" "$spectroscopy" --check
```
