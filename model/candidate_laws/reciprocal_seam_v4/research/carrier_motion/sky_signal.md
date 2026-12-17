# Where does the sign of the delayed electric signal go?

**The receivers can extract a signed component in the filters used to reconstruct the Maxwell field. A single bounded write fades from every fixed smooth Maxwell test in the regular refinement.** Both findings matter. The measurement can detect the sign at finite resolution. Extending the effect to physical scales needs evidence for the source at those scales.

[Programme](RECONSTRUCTION.md#one-catalogue-entry) · [Six archived placements and original follow-ups](field_footprints.json) · [New readings](sky_signal_arms.json) · [Inverse and continuation](sky_signal.py) · [Results](sky_signal.json) · [Checks](test_sky_signal.py) · [Finite identities](SkySignal.lean)

## 2a · Six signed comparisons

Use release `20261203-electric-seams-v1`, Level 202, run `level202-r13952`, seed 2026120202, shot zero, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The placement and source write are archived. All subsequent readings are simulated follow-ups. Use each of the six ten-face windows with the exterior fixed as in the [catalogue response](catalogue_field.py). On separate copies apply the original electric change, its opposite or zero, with zero initial magnetic change. Count matched written face comparisons. These stops measure no independent physical flight time.

At the first signal the source on 1358954742–1358954748 writes $d=3$ in thirds. Each receiver, 1358954730 and 1358954733, reads its two side ports at the next twelve stops. Their negative sum predicts its central seam by conservation of divergence. The reserved central readings agree exactly and the two ends have opposite signs. The same test runs for the other five placements.

For one port let $E_n$ be its signed change, $Q_0=E_0=0$, $Q_n=(E_n+E_{n-1})/2$. Reflect the sequence of means evenly. Use oriented incidence rows $a,b$ for the source and receiver and $K=C^\mathsf{T}C$ for the face step. The [impulse identity](CatalogueField.lean) gives a second difference and a binomial average,

$$
H_n=9(2Q_n-Q_{n-1}-Q_{n+1})=d\,b^\mathsf{T}\cos(n\theta)a,\qquad
D_M=4^{-M}\sum_{n=-M}^M\binom{2M}{M+n}H_n
=d\,b^\mathsf{T}(I-K/36)^Ma .
$$

In a mode, $\cos\theta=1-K/18$. Each additional average multiplies by $(1+\cos\theta)/2$. The top cosine coefficient is nonzero, so the averages determine the original history. An independent inverse recovers all 432 readings of the original launches, their 432 reversals and 432 blanks. With absolute error $\epsilon$ per stop, each $D_M$ has error at most $36\epsilon$. The simulation uses exact rational arithmetic for these checks.

| Receiver and orientation | $D_1$ on ten faces | $D_2$ on ten faces | $D_2$ with regular exterior |
| --- | ---: | ---: | ---: |
| 1358954730 → 1358954733, signal | −1/12 | −5/36 | −59/432 |
| 1358956429 → 1358956431, cancellation | 0 | 0 | 1/432 |

In the fixed cancellation control, 1358956429 reads $+29/12$ toward 1358956421 and $-29/12$ toward 1358956426 at $M=1$. A silent seam can have a bright neighbour. The last column is a separate mathematical prediction. It retains the oriented contacts and fills the exterior with a fully enrolled regular mesh. The third stop resolves the difference for exact readings.

## 2b · How two components enter the Maxwell field

Apply the [regular patch normalization and Theorem 20.3](../../../../../paper/tex_fragments/RECIPROCAL_SEAM_SURFACE_SKY.tex) to the continuation. The directions below are the two **surface** components of a difference. No source position in physical space enters the calculation. For each registered face, follow its six ordered sides to the six neighbouring face centres and check every shared orientation. At each receiver the side directions meet at 120 degrees. Each end independently solves two linear equations and predicts the component on the third seam. This agrees at a common edge for every width. The two vector estimates can differ at finite width.

Take spacing $1/R$, $c_0=\sqrt{3/2}$, $v_0=\sqrt3/2$, $\kappa=18$ and $L=\sqrt{c_0/(\kappa v_0)}/c_0^2$. The spatial observable with mean change $D_M$ is $b^\mathsf{T}(I-K/36)^M C^\mathsf{T}E$ at launch. On transverse fluctuations $C^\mathsf{T}E=Kq$. Accordingly

$$
S_R=L R^{7/2}D_{24R^2}
\quad\text{tests}\quad
\partial_{u_b}(-\Delta)e^\Delta\phi,\qquad
\sqrt R\,S_R\longrightarrow
L d\,\frac{v_0}{8\pi}\,u_b\cdot u_a.
$$

Indeed, for planar momentum $p$, $k=|p|$, the symbol is $K= c_0^2 k^2/R^2 + O(k^4/R^4)$. The power tends to $e^{-k^2}$. The two differences give $(p\cdot u_a)(p\cdot u_b)/R^2$ to leading order. The measure is $v_0\,d^2p/((2\pi)^2R^2)$. Integration gives the displayed coefficient. A quadratic lower bound on the symbol in a primitive cell provides Gaussian domination. The numerical calculation uses a period $64R+8$. Each coefficient's wrap error is bounded by $4e^{-72}$ before floating-point roundoff, by the two coordinate tails of a lazy walk with $24R^2$ steps of size at most one.

Use the angular functions $i\cos\alpha/\sqrt\pi,i\sin\alpha/\sqrt\pi$ in the planar Fourier reader. Their conjugate symmetry gives real measurements. Their orthonormality gives the same two independent current covariances as the examples of Theorem 20.3. This choice implements the [incident difference channels](../../../../../paper/tex_fragments/RECIPROCAL_SEAM_LOCAL_FRAMES.tex). The original even examples at the source midpoint annihilate the odd dipole. In the new pair the derivative $J'$ multiplied by $-ik^{3/2}e^{-k^2}/\sqrt{8\pi}$ for positive frequency gives the displayed test. Its variance in the stated vacuum is $\int_0^\infty k^6 e^{-2k^2}\,dk/(8\pi)>0$. Matching changes of means by the temporal calculation alone does not establish this noise law.

For the first signal, at $R=32$ the two vector estimates differ in norm by less than .00000434. The limiting norm of $\sqrt R$ times the vector is .0193171. The electric contribution of this one angular channel has norm $\sqrt{w}\,\|\vec S_R\|/(4\pi^{3/2})$ for solid angle weight $w$. This uses one spacetime test in the norm closure. With a smooth low-frequency cutoff, extend the specified delay multiplier off the null cone by replacing $e^{-k^2}$ with $e^{-(\omega^2+|p|^2)/2}$ and using the signed frequency $\omega$ for the odd imaginary factor. This gives a real Schwartz test in spacetime. Smooth compact cutoffs approximate it and the omitted low-frequency norm tends to zero by the displayed variance. The norm avoids choosing a sky bearing. Reversing the launch reverses the vector, while changing the filter width can change even the sign at a given seam.

## Why a fixed smooth detector loses the isolated source

On the regular continuation a dipole with faces $x_+,x_-$ and zero initial magnetic change has transverse scalar amplitude at matched write $n$ proportional to

$$
d\,(e^{-ip\cdot x_+}-e^{-ip\cdot x_-})
\frac{\cos((n+1/2)\theta)}{K\cos(\theta/2)} .
$$

This formula concerns the free transverse field. The static divergence part stays separate. On a primitive reciprocal cell the difference has magnitude at most $k/R$, $K\ge c k^2/R^2$ and $\cos(\theta/2)\ge\sqrt{3}/2$. The measure and field normalization contribute $R^{-3/2}$. Every fixed filter $f$ with $\int |f(p)|\,d^2p/k$ finite therefore gives at most a constant times $|d|/\sqrt R$ times that integral. The current derivative on a smooth Maxwell test satisfies this condition, with rapid decay at large frequency. The same estimate applies with the temporal sign reversed.

By linearity a necessary condition for a nonvanishing smooth response at a fixed nonzero angular weight is that the total absolute writing on the patch grow at least as $\sqrt R$ along the responding sequence. Cancellations can remove it. A decreasing angular weight costs an additional factor $\sqrt w$. Multiplying an output by $\sqrt R$ magnifies the noise too. This result concerns isolated electric writes under the indicated limits. A different spatial preparation, changing aperture or source driving the field repeatedly requires its own calculation. No actual angular support, particle species, gravity or fixed physical scale has been inferred.

## A sharp preparation and a spare prediction

[Strict columns and placements](sky_signal_writes.json) · [Spatial and angular means](sky_signal_train.json) · [Calculation](sky_signal_train.py) · [Independent checks](test_sky_signal_train.py)

On the regular continuation take $R=N^2$ and $U=L v_0/(8\pi)$. Translate the first launched dual bond $x\to x+v$ by $jv$, $j=0,\ldots,2N-1$. Successive seams cross opposite sides of one hexagon. No two active owners share a contact except the intended pairs. Place the same double and vacancy at each pair and single loads everywhere else. A balancing preparation can use three positive singles per double and one unit of incoming flux per positive single. The check builds such a reference with 64 pairs, including its incoming and outgoing divergence. Compare each treatment to its own incoming reference. Every strict attempt gives +3 or zero with probability one half each. Reversing the pair gives −3 or zero. All outcomes count. The calculations sum the independent sharp distributions without conditioning on successful writes.

For a source and detector at rescaled separation $X$ the coefficient of one unit in $S_R$ is

$$
\frac{U}{\sqrt R}e^{-|X|^2/4}
\left(u_a\cdot u_b-\tfrac12(u_a\cdot X)(u_b\cdot X)\right)+o(R^{-1/2}).
$$

Insert $e^{ip\cdot X}$ in the Gaussian integral and differentiate twice. The asymptotic is uniform across the shrinking row by domination. Its span is $2/N$. At the first receiver $u_a\cdot u_b=1/2$ and $X\to0$. Reserve a parallel detector $2R$ dual steps along $v$. Its limiting factor is $-1/e$. The two means tend to $3U/2$ and $-3U/e$. The ratio tends to $-2/e$ without a fitted amplitude. The shift variance from independent writes is $O(1/N)$. Alternating the signs preserves the unsigned charge statistics and cancels the leading term.

| At $R=1024$ | Near mean | Spare mean | Spare standard deviation from writes |
| --- | ---: | ---: | ---: |
| Aligned | .0096484 | −.0068764 | .0008597 |
| Reversed | −.0096484 | .0068764 | .0008597 |
| Alternating | .0000002 | −.0000037 | .0008597 |

These are numerical finite-width predictions with no calibration to the spare answer. The tests independently evaluate its first case by full polynomial quadrature and exhaustive launch outcomes. For the larger calculations the period is $64R+16$. The nearest images are at least $60R$ away in one coordinate. The multiplier frequencies outside $[-16/R,16/R]^2$ contribute at most $4\exp[-8\cdot16^2/(3\pi^2)]$ per difference before the field normalization, using $\sin(|x|/2)\ge |x|/\pi$ on a primitive cell.

### One smooth Maxwell component on many bearings

Use $R$ separate patches on an equal-area grid of $N$ polar cosines and $N$ longitudes with midpoint bearings. Match the local time origins of the sharp preparation and the transmitted filter. At each bearing make two aligned attempts on successive disjoint seams. Send the positive local axis to the normalized transverse projection of a common polar axis. The measured local component is the reversal of the side toward 1358954731 in the first template. This correspondence and the independent copies are supplied.

For polar cosine $z$ the mean polar projection is $3U\sqrt{1-z^2}/\sqrt R+o(R^{-1/2})$. The angular factor per bearing is $1/(2\pi\sqrt R)$. The uniform angular average of the square root tends to $\pi/4$. The limiting smeared polar electric reading is therefore $3U/8=.00241464$ to the displayed precision. At $R=1024$ the mean is .00241875 and the write standard deviation is .00005548. Changing the transverse orientation at alternate longitudes cancels the mean at every even $N$. Vacuum fluctuations are separate.

The squared norm of the vector of local mean changes tends to $(3U)^2$, the same as for the single spatial row. Each actual channel shift is bounded by a constant times $1/\sqrt R$ on every branch. Their total squared norm stays bounded. The variance of a fixed smooth weighted reading from the writes goes to zero as $1/R$, even though the unsmeared random responses can fluctuate in norm. This uses $2R$ attempts across all patches. Their order is necessary on this grid, since the angular factor times the per-unit bound is $O(1/R)$. A constant microscopic charge budget would lose this comparison. No bounded total physical energy, population of aligned sources on one recorded sphere or automatic identification of the delay axes follows.

### Refining each patch before increasing the number of bearings

The $2R$ count uses the same refinement index for the surface and for the angular grid. [Theorem 20.3](../../../../../paper/executable_observer_construction.pdf#page=68) takes the patch limit first. Fix $N^2$ bearings and use $2m$ consecutive attempts on each patch of mesh $1/(mN)^2$. Their span is $2/(mN^2)$. The per-unit response is $U/(mN)+o(1/(mN))$ uniformly along that row. For fixed $N$ the mean therefore tends to $3U/N$ with write variance $O(1/(mN^2))$. Then increase $N$. The same angular average gives $3U/8$. This sequence uses $2mN^2$ microscopic attempts. The [finite normalization](SkySignal.lean) and [proof of the limits](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=266) keep the two costs distinct.

The [numerical check in this order](test_sky_signal_train.py) holds the grid at 4, 16, 64 and 256 bearings in turn. At each grid it compares one, four and sixteen pairs of attempts per bearing. At sixteen pairs the relative error in the axial mean is below .00027 on every grid. With 256 bearings the angular integral after the patch limit is .00242624, within .000012 of the finer-grid limit.

## Replay

From the research checkout run the following.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
d=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B ../large-defect-collider/science/paired_space/sky_signal_arms.py --rer . --verify
.venv/bin/python -B -m "$m.sky_signal" | cmp - "$d/sky_signal.json"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$d/test_sky_signal.py"
(cd Lean && lake env lean -DwarningAsError=true "../$d/SkySignal.lean")
.venv/bin/python -B ../large-defect-collider/science/paired_space/sky_signal_writes.py --rer . --verify
.venv/bin/python -B -m "$m.sky_signal_train" | cmp - "$d/sky_signal_train.json"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$d/test_sky_signal_train.py"
~~~
