# Can charge probes recover the sender's spin correlations?

**Yes, with three contacts at each end and the electric price active.** At exposure 38 R and T read a CHSH score of **2.417 to 2.529** on successful arrivals. They choose the settings after the arrival flag. Only about 62 in a trillion prepared attempts succeed. The same test gives .846 to .856 at exposure 64. On the [earlier two-contact release](WEAK_CORRIDOR.md) these spin probes can never exceed 2 together at any wait.

[Simulation and counters](weak_polarization.py) · [Independent contractions and controls](test_weak_polarization.py) · [Current calibration](WEAK_RETURN.md#which-line-and-which-spin-comparison) · [Contact verification](WEAK_PORTS.md)

## Which observer keeps which record?

Use replicas of booking 79044661257994 on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. R 1553752999 keeps a local two-level reference. T 1553752644 keeps the received charge. R requires the uniform D back and T accepts **every** direction on the same minimum U,L,L doublet line. The four active stocks are then accounted for. The common flag precedes the choice of either setting. No spin, orientation or reference result enters the flag.

Take the [same preparations, sharp electric readings and neutral exchange clocks](WEAK_CORRIDOR.md#a-sharp-field-release). Add a vacant leaf at 1553752997 port 1 opposite R port 2 and one at 1553752647 port 3 opposite T port 0. Start both new links at zero. These pendant edges introduce no cycle or initial divergence. The endpoint electric prices remain 35/16. The magnetic evolution and strict repairs stay parked. The extra vacancies, switches, clocks, coherent controls, comparisons and fixed supports are supplied. This is a new finite exchange simulation.

Evolve all 792,540 placements of U, two identical L and D under the 74 unit exchanges and the signed electric price. The two extra readings in thirds are three times the respective negative flags. Include the T leaf downstream of all four path cuts. The old leaf offsets are $-99/28$ and $-93/28$. At a successful placement every contributing history has the same net writes because the active exterior links form a tree. The field keeps no record of the final spin direction.

## How to use charge probes alone at T

Use the [two perpendicular slow probes](WEAK_MOMENT.md). On the lower U,L,L line their retained real matrices are $aJ_x,aJ_y$, where $a=9g/(11\sqrt{60})$ and $g=(10+7\sqrt2-2\sqrt5+7\sqrt{10})/60$. Put $X=iJ_x,\ Y=iJ_y,\ Z=-iXY$. The [projected current identity](WEAK_MINIMUM.md#equal-readings-and-their-deciding-test) gives the Pauli relations on this entire line. There is a second angular factor. T never measures it.

Use the supplied coherent probe and its inverse. Attenuate its good arm by $\sin(\pi/50)/a<1$, include the phase $i$ and call the resulting unitary on the apparatus $U$. Let $P$ select the input line with a clean apparatus and $Q$ the retained arm. Every unit input in $P$ maps to a good and a refused component with lengths $\sin(\pi/50),\cos(\pi/50)$. Inner products within each family are preserved after normalization because the retained map is a scalar times a unitary. Starting with $U$, apply the reflections $I-2Q$ then $2UPU^\dagger-I$ twelve times. On each plane the angle from the refusal axis advances by $2\pi/50$ per pair and reaches $\pi/2$. This implements the signed unitary coherently with no setting-dependent refusal. For Z compose both operations with the factor $-i$. Read either sign by interfering its controlled unitary with identity. The coherent reflections use supplied line filters. Simply dropping unsuccessful probe returns could change the comparison.

Let $v$ be the real normalized lower projection of the original sharp triple $(4,2,10)$. R first measures $Z$ and requires plus, probability $1/2$ since $v$ is real. Put $u=(I+Z)v/\sqrt2$. Start the reference in equal superposition and apply X on one branch to prepare
$$
 (|0\rangle u+|1\rangle Xu)/\sqrt2.
$$
This entangles only the measured spin with the reference. The two columns intertwine all three Pauli operators, as the test checks directly. All subsequent controls on the route are independent of the reference. In the real frame $v,J_xv,J_yv,J_xJ_yv$ the real part of the mean launch density is $I/4$. Thus the [switch work](WEAK_SWITCH.md) has mean $1/2$ and variance $729/1760-23\sqrt{10}/4400$ in the corresponding exchange units. Indeed R's occupation of the three contacts has first two moments $3/4,227/220-23\sqrt{10}/1100$ by tracing the sharp projector over words. T's independent occupation has both moments $1/4$. The test also applies the full release generator to the joint input.

## What rules out a single classical report?

Choose independent fair settings. R uses the reference Pauli directions $(-1,0,-3)/\sqrt{10}$ and $(5,-2,-1)/\sqrt{30}$. T uses Y and Z. Add the first three product means in this order and subtract the fourth. For any shared list of signs the sum is $a_0(b_0+b_1)+a_1(b_0-b_1)=\pm2$. Mixing lists, including local randomized responses, cannot exceed 2 if the list is independent of the settings and each answer uses only its local setting. This is a comparison of the simulated instruments. No spacelike separation or laboratory Bell experiment is assumed.

For the original contacts the reflection at T fixing ports 2 and 8 preserves the entire release and initial uniform D. For three contacts with electric prices parked, another reflection fixes 8 and interchanges 2 and 0 together with their two empty leaf slots. The exchange and the terminal tests respect this interchange. In either case T receives only the real reflection-even two-plane. The integer projector traces in the test give dimension two. Every compressed spin operator is $i$ times a real skew matrix on that plane. Such matrices are proportional and share one eigenbasis. Both signed measurements therefore reduce to reading one index and randomizing locally according to the corresponding eigenvalue. For an arbitrary reference, conditioning its answers on that same index gives a classical mixture. This argument concerns spin measurements after the common flag. [Other angular measurements](WEAK_SUPPORT.md) can retain more information.

With prices active, a negative visiting one of the original leaves has a different electric bill from visiting its new twin. The second reflection breaks. Direct propagation gives the following results. In the marked comparison R copies the reference bit before release and leaves the copy unread.

| Electric price | Exposure | Reference | Arrivals | Predicted score | Simulated interval |
|---|---:|---|---:|---:|---:|
| Active | 38 | Coherent | 139,586 | 2.45369 | 2.417 to 2.529 |
| Active | 38 | Marked | 139,984 | 1.08084 | 1.022 to 1.135 |
| Active | 64 | Coherent | 24,716,525 | .85212 | .846 to .856 |
| Active | 64 | Marked | 24,723,545 | .11938 | .115 to .124 |
| Parked | 38 | Coherent | 4,186,733 | −.72836 | −.740 to −.719 |
| Parked | 64 | Coherent | 106,459,494 | −.12163 | −.124 to −.119 |

We explored even exposures from 20 through 72, input axes and detector directions before choosing these settings. The counters simulate fresh draws from the computed model at fixed settings. This is an existence test on the specified construction. It gives no independent experimental confirmation of the model.

## Do all four directions arrive?

**The sharp active transfer has rank four at every nonzero algebraic exposure.** Repeat the [exact two-direction argument](WEAK_SUPPORT.md#what-the-exchange-clocks-can-distinguish) on the enlarged graph. At each end form the four unnormalized columns from triples $(0,1,j)$ with $2\le j\le5$, including a uniform D opposite. Call these $L$ and $R$ in source and receiver order. Use the same numerator $\sqrt{10}A+B$. In the series
$$
 R^\top \exp(z\,168H)L=\sum_k z^k R^\top (168H)^k L/k!
$$
reduce modulo 1009 at $\sqrt{10}=162$. The coefficient matrices below degree 45 vanish in this reduction. The determinant coefficient at degree 188 therefore uses only orders 45 through 53. The [full integer test](test_weak_polarization.py) expands all 24 permutations and gets **953 modulo 1009**. Every factorial through 188 is invertible there. This proves a nonzero coefficient over the original number field.

The determinant is a finite sum of exponentials with algebraic frequencies and coefficients. Combine equal frequencies. Lindemann–Weierstrass therefore excludes a zero at any nonzero algebraic $z=-it/168$. At exposure 38 the four calculated singular values range from $2.987\cdot10^{-6}$ to $1.256\cdot10^{-5}$. Rank by itself would permit severe attenuation and gives no CHSH bound above two.

## Reproduction and precision

Run `python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_polarization`. Use `--scan` for the transfer matrices across the exploration, `--park` for the changed generator and `--reverse` to propagate the four receiver columns and transpose the result. The latter uses radius 16 instead of 15 and the same centre 12. The two calculations on Windows and Ubuntu agreed within $6\cdot10^{-18}$ per complex entry at both reported waits. The test compares the projected recurrence with a dense exponential and checks the product means by a direct tensor contraction.

Each bank starts **after** preparation, with $2^{51}$ copies. The earlier preparation costs include the [sharp triple and line flag](WEAK_SPLIT.md), leaf vacancy factors $10/12,6/12$ and the extra half for spin. The output retains every failed passage and all sixteen setting and sign counts. Use aggregate binomial and multinomial draws with seeds 79044661258072 and 79044661258073. For $n$ arrivals the single-trial score is four times the signed product, range eight. Use radius $8\sqrt{\log(8192/.01)/(2n)}$ and exact binomial rate limits with the same per-tail allowance $.01/8192$. The union bound gives simultaneous counting coverage above 99% conditional on the calculated probabilities.

The kinetic bound is 24 and the electric change ranges from $-57/56$ to $9/4$. For radius $r$ the Chebyshev expansion stops before $k=\lfloor1.5rt\rfloor+96$. From there $|J_k(rt)|\le(e rt/(2k))^k$ bounds the exact tail by a geometric series. The reverse comparison checks floating point separately. For a normalized transverse packet with deviation at most $10^{-12}$ in thirds, the same tree argument as in the [support calculation](WEAK_SUPPORT.md) adds at most $\sqrt{171}\,10^{-12}/18$ to the generator in each fibre after a common phase. At exposure 38 the amplitude error is below $2.8\cdot10^{-11}$. Normalizing the successful part costs at most twice that divided by $\sqrt{6.22\cdot10^{-11}}$. The change in the score is at most eight times that norm difference, below .00006. The sampled table uses the sharp limit.

The arriving charge thus retains a nonclassical spin comparison despite the unsteered exchange. The measurement distinguishes a classical relay on this menu. It leaves the spacetime spin assignment, independent recoil calibration and electron family open.
