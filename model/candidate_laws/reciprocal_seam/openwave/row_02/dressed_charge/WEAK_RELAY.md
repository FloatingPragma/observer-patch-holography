# What can the observer holding one negative measure?

**R's reference and the three positions of a negative single at Z give a negative entanglement witness.** Z also measures motion under a local push. At the same relay with the same scale, the impulse divided by the speed response changes from 2.264–2.266 to 2.220–2.222 exchange exposures per squared slot when R changes the release duration. An alternative impulse gives one in both cases. The following comparison explains the difference.

[Detector banks](weak_relay.py) · [Independent inventory, witness and impulse checks](test_weak_relay.py) · [Three-contact release](WEAK_POLARIZATION.md) · [Charge and load cuts](WEAK_RESPONSE.md)

## Which negative is present?

Use new replicas at booking 79044661257994 on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. R 1553752999 prepares the [same spin and two-level reference](WEAK_POLARIZATION.md#how-to-use-charge-probes-alone-at-t). T 1553752644 starts with uniform D. Keep the 74 unit exchanges and sharp electric prices, with repairs, magnetic advance and other operations parked. The relays in order are Z 1553752996 with slots (3,8,1), 1553752664 with (2,10,0) and H 1553752688 with (3,2,10). Use neutral exchange clocks as in the release. No terminal arrival enters this experiment.

At the four successive cuts compare downstream increases over the T opening, including its leaves. Let $Q$ count extra negatives from signed field changes in thirds divided by three. Let $N$ count extra load. For the stocks U,L,D these two counts before subtraction are respectively $(0,1,1)$ and $(1,1,2)$. The observers coherently compute the four pairs and copy only a pass bit, then undo the computation. Require $Q=N=(1,1,1,0)$ for H or $(1,0,0,0)$ for Z. The load comparator is supplied.

Equality implies exactly one of U and D downstream at every cut. They occupy opposite end groups, each group including two leaves. The step then gives exactly one L at the requested relay and the other L with U. Each choice of the end containing D gives 14 choices of D, 14 of U and 13 of the remaining L. Thus each of the three slots has the same 5,096 endpoint configurations. For fixed endpoints the signed field is identical across those slots by the tree writes. Tracing the endpoints and their fields gives a three-slot system and R's retained two signs. Ordering the indistinguishable L's for enumeration makes no additional record.

## What survives at the relay?

With the relay isolated, measure its three slot projectors and the real and imaginary exchange on each pair, scoring zero on the third slot. A coherent sum or difference comparison on that pair, with a quarter-turn for the imaginary reading, implements these supplied measurements. R measures identity or one of three Pauli axes. Use independent copies for the 36 products $O$. Randomize ties to signs with equal probability.

For a normalized six-vector $v$ in slot then reference order put $W=(vv^\dagger)^{T_R}$, transposing the reference block alone. The weighted mean with weights $\operatorname{tr}(OW)/\operatorname{tr}(O^2)$ gives $\operatorname{tr}(W\rho)$ since the products are orthogonal and span the Hermitian matrices. On a product $x\otimes y$ this score is $|v^\dagger(x\otimes\bar y)|^2$. No mixture of products gives a negative mean.

| Relay and release exposure | Pass probability | Joint score | Copy slot first | Park electric price during release |
|---|---:|---:|---:|---:|
| H 19 | .129623 | −.023665 to −.023663 | .122598 to .122600 | .006767 to .006770 |
| Z 28 | .125303 | −.032235 to −.032232 | .138882 to .138884 | .068749 to .068752 |
| Z 30 | .109988 | −.016307 to −.016304 | .135679 to .135682 | .034951 to .034955 |

The probabilities are calculated. The remaining columns use simulated counts. The vectors in `PROBES` were rounded from exploratory diagonalizations before sampling. The search covered all three relays at exposures 19, 24, 28, 30, 31, 32, 33, 34, 36 and 38. A positive witness leaves entanglement undecided. The negative scores concern **orbital alternatives at the relay** correlated with R's original reference. They do not assign intrinsic spin to one L.

## The scale and its work

On other copies park every external contact and open only the two consecutive local exchanges. Number the three slots by $X=-1,0,1$. This ruler is internal to the relay. The field price is common. A separately sampled neutral two-slot comparison gives $\cos g$ at one exposure, with $0<g<\pi$. In these units the two local swaps give

$$
 H_g=\frac{g}{2}\begin{pmatrix}1&-1&0\\-1&2&-1\\0&-1&1\end{pmatrix}.
$$

Let $C_d=\sum_j\rho_{j+d,j}$ after ignoring R's result. Choose a nearest pair uniformly and read its real or imaginary exchange. The signed means give the two components of $C_1$. For the outer pair use a fair coin to replace half the readings by a random sign, giving the components of $C_2$. A phase $e^{iqX}$ sends $C_d$ to $e^{idq}C_d$. Use a separate pilot to apply minus the measured argument of $C_1$ and keep this setting on new copies. Subsequent symbols refer to that adjusted input. The zero-push speed is tested separately.

A direct commutator gives $v(q)=g\operatorname{Im}(e^{iq}C_1)$. Estimate each speed from four position measurements at $0,h,2h,3h$ with weights $(-11,18,-9,2)/(6h)$ and $h=.025$. The derivative error is at most $h^3(1.5)^4/4$ for the tested gains. Indeed the interpolation remainder at the first node uses $6h^3/4!$ times a fourth derivative. Centring the spectrum $[0,1.5g]$ bounds each commutator by $1.5g$ in operator norm. The position has norm one. These speed readings therefore include a finite step allowance.

The response $s=[v(\pi/2)-v(-\pi/2)]/2$ is the exact slope at zero. Independently sample a uniform edge, scoring +1 on odd and −1 on even. Its mean is $w(q)=\langle H_g\rangle/g-1$. The work curvature $g[w(\pi)-w(0)]/2$ must equal $s$. Also predict $v(.4)=v(0)\cos(.4)+s\sin(.4)$ on new copies. At Z 28 the slope is .24290 to .24312, the work reading is .2430172 to .2430181, and the forecast .09451 to .09478 meets .09453 to .09474.

## Which impulse?

Use the finite packet's phase distribution on $[-\pi,\pi)$ with density
$$
 [1+2\operatorname{Re}\sum_{d=1}^2 C_d e^{id(q-p)}]/(2\pi).
$$
This is the Fourier intensity of the three amplitudes, averaged over any mixture. Integrating $p$ and differentiating at $q=0$ gives $2\operatorname{Re}(C_1-C_2)$. Using $\sin p$ instead gives $\operatorname{Re}C_1$. Divide each slope by the measured speed slope in the same bank design.

| Relay | Principal angle, gain 1 | Principal angle, gain ½ | Sine, gain 1 |
|---|---:|---:|---:|
| H 19 | 3.61397 to 3.61808 | 7.22449 to 7.24084 | .99938 to 1.00052 |
| Z 28 | 2.26395 to 2.26588 | 4.52602 to 4.53370 | .99960 to 1.00046 |
| Z 30 | 2.22013 to 2.22184 | 4.43857 to 4.44537 | .99962 to 1.00039 |

Both choices have unit slope at small phase. More generally $b\sin p+(1-b)\sin(3p)/3$ has that slope for every $b$. There is no third harmonic on these three slots. Its response ratio is therefore $b/g$ whenever the denominator is nonzero. Even a neutral movable stock with the same exchange has this property under the same phase control. A narrow-phase convention alone cannot calibrate the impulse for these preparations. The switch, pilot and slot controls are supplied and can do work. No test here measures a physical distance, a conserved free momentum or the [missing independent additive price](../coherent_reference/split/REFERENCE.md).

Run `python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_relay` and repeat with `--park`. Seed 79044661258113 uses $2^{51}$ simulated prepared trials per setting. The counters give failed flags and both signs. For $n$ accepted trials use signed radius $2\sqrt{\log(8192/.01)/(2n)}+10^{-10}$. Condition on the pilot for later settings. Fewer than 4,096 means per run give simultaneous counting coverage above 99% under the calculated probabilities. The [release precision checks](WEAK_POLARIZATION.md#reproduction-and-precision) apply to the half evolution.
