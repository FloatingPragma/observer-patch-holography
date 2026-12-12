# Can the moving-line prediction survive a light path?

The [closed tree](BAND_EDGE.md) gives one centre for the 32 measured pairs of lines. On reopening a single hexagon the **first two pair centres differ by more than 0.000382** on the path prepared from zero field. With the preloaded returns the difference exceeds 0.009415. Both exceed four times the original clock resolution. The [calculation](lit_guide.py) includes the response of the loop to the charge and bounds the effect of every oscillator occupation.

## The same owners with one additional contact

Use the [66-position setup](ALTERNATING_SOURCE.md) around 2661 and 2663 on Level 4, seed 2026120113 of `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Restore just the field link 1318–1319 on the replica. Both the [preloaded calibration](NEUTRAL_CLOCK.md) and [the sharp transfers from zero](NATIVE_ARM.md) give the same oriented hexagon. The path crosses it on two consecutive edges from 5017 through 5019 to 5016, at indices 32, 33 and 34. The [one-hop detector](OPTICAL_RETURN.md) fixes the orientation, two areas, free turn $\theta$, frequency $\nu=\theta/h$ and quadratic rate $\Omega=\sin\theta/h$. The first owner counts continuing comparisons with $h=1/3$. Clock signals and coherent acquisition below are proposals on the replicas.

At each lower position let $r$ be the sum of the oriented tree readings around the loop, putting zero on the additional edge. Relative to the tree the minimum electric energy decreases by $r^2/216$ on projecting out the six-link boundary. Write $V_j$ for that minimum less the smallest minimum anywhere on the guide.

| Preparation | Circulation through index 32 | Index 33 | From 34 | Energy changes in the two hops |
| --- | ---: | ---: | ---: | --- |
| Initially zero links | −3 | 0 | +3 | −1/24, +1/24 |
| Preloaded | −5 | −2 | +1 | +1/72, +7/72 |

Both tree spectra agreed after one common shift. Opening the face reveals a difference in the side fields. On the first arm even the zero mean cost of an abrupt hop from a separately relaxed field changes when the receiver [retains the original loading history](OPTICAL_RETURN.md#can-the-charge-transfer-supply-exactly-the-pulse).

## The coupled spectrum

Use the [principal rotation generator](RELEASE.md) for the free mode. In the local oscillator frame at each position the diagonal is $V_j+\nu n+Jd_j/2$ with path degree $d_j$ and $J=1$. The forward hop is $-J/2$ times a unitary $W_j$. This is the identity except on the two rim crossings. There it is the real displacement $D(\alpha)$ with $\alpha=1/\sqrt{24\Omega}$. The adjoint gives the reverse. The exchange quadratic is a sum of $J\|\psi_{j+1}-W_j\psi_j\|^2/2$. It lies between zero and $2J$ on normalized inputs.

By min–max the first 66 frequencies are at most $R=\max V+2J$ using the zero-occupation subspace. All remaining frequencies are at least $\nu>R$. Truncate only for the computation, keeping occupations zero through $k-1$ on every site. Write $A$ for the compression and $B$ for its coupling out. The omitted block has floor $k\nu$. For each of the first 66 eigenvalues the Schur complement and min–max give

$$
\lambda_i(A-B^\dagger B/(k\nu-R))\le\lambda_i(H)\le\lambda_i(A).
$$

For the lower bound count negative directions after eliminating the positive omitted block at any trial energy below $R$. Endpoints follow by continuity. Only three sites enter $B^\dagger B$. If $D$ is the compressed displacement, the leakage on the left is $(I-D^\dagger D)J^2/4$, with the reversed product on the right and their sum in the middle. Between the two outer sites the forward term is the compression of $D(2\alpha)$ minus the square of the compression of $D(\alpha)$, times $J^2/4$. The cross term matters because the two hops can reach the same omitted state.

The widths with $k=6$ are below $3\cdot10^{-10}$ including a numerical padding of $10^{-10}$ per side. These evaluations use floating point. The analytic truncation bounds hold for the exact matrices. An [independent calculation](test_lit_guide.py) keeps eleven levels, shifts oscillator origins instead of applying displacement matrices at hops, and checks every low eigenvalue. A direct 14-level multiplication separately checks the omitted Gram matrix at $k=3$.

## What the first owner can resolve

Here the sharp correction puts the lower at index zero. It takes 33 comparisons after loading to reach 5017. The [single-hop control](OPTICAL_RETURN.md#can-the-charge-transfer-supply-exactly-the-pulse) aligns at index one and takes 32. The extra step preserves the occupation distribution and changes the phase of a subsequent unfiltered hop.

For a uniform random position route the sharply aligned lower there. Follow every enrolled loading step, including an equal wait in the assignment already at the first mobile site. A deposit of $d$ thirds with the loop orientation adds $d\alpha/3$ to the coherent amplitude, then each comparison multiplies it by $\exp(-i\theta)$. A zero-occupation test succeeds with probability $\exp(-|\beta|^2)$ at amplitude $\beta$. The minimum over sites is above 0.915 from zero and 0.939 on the preloaded arm starting in its relaxed entrance field. The independent replay uses rational two-face steps. Retain the failures and retry the **same site** until accepted to preserve uniform sampling. Occupation selection is supplied.

Use the duration register of the [band clock](BAND_EDGE.md#clock-protocol-and-finite-count-error). Wait at the selected site before starting the coherent release. Compensate its known parked phase $V_j$ on the register so every trial has the same frequency reference. The zero-point phase is common. This register compares releases under one simultaneous generator. It requires the parked field calibration and a coherent control of release time.

To control aliases, now take $k=1$ and let $P$ be the zero-occupation block. For a normalized high eigenvector at $\lambda\ge\nu$ its vacuum component equals $(\lambda-A)^{-1}B^\dagger$ applied to the outside component. Summing squared norms over those eigenvectors and dividing by 66 bounds the high-line weight by

$$
\operatorname{tr}[(\nu-A)^{-1} B^\dagger B (\nu-A)^{-1}]/66 < 0.00033 .
$$

Indeed the squared resolvent decreases with $\lambda$ and the sum of outer products of the outside components is bounded by the identity. Conversely a low eigenvector has vacuum weight at least $1/(1+\|B\|^2/(\nu-R)^2)>0.92$ by solving its outside equation. Thus each true low line contributes at least $0.92/66$ to the uniform mixture. The probability of its nearest bin is at least $4(0.92)/(66\pi^2)$. A bin more than 16 steps from every low line has probability at most $0.00033+1/1024$ even if every high line aliases into it. The original 230-hit threshold in 65,536 trials lies between those rates. Binomial exponential tails over all $2^{24}$ bins and the 66 nearest ones put the probability of missing a line or reporting a false enclosure below $3\cdot10^{-12}$ per setting. The separation of the lines exceeds four radii. These are sample-size bounds, without a new count acquisition.

## Discriminating observations

Number the low lines from zero. The [original law of paired frequencies](BAND_EDGE.md#the-full-finite-spectrum) predicts equal means for $(32,34)$ and $(31,35)$ for **every** gain, offset and edge. The two means now read about 1.042390 and 1.042007 for the charge-change preparation, or 1.095645 and 1.105060 preloaded. This rejects the same pairing, with the old indexing, even allowing clock error on both predictions and readings. It does not exclude other modes or an asymptotic description.

Keep the minimum electric costs but suppress the oscillator displacement. This changed dynamics predicts a different spacing of lines 6 and 65 on the charge-change preparation by more than 0.00154. On the preloaded preparation the spacing of lines 6 and 61 changes by more than 0.00165. The response is sensitive both to the static electric preparation and to the dynamic field. [Reproduction](README.md#reproduction)
