# Retarded passage through a single row

This derivation uses [the local response proof](../LIMIT.md) through its weak meeting limit. Here the measured result is a pair of [transmitted pulse comparisons](NOTE.md). No metric, ray deflection rule or trajectory of a material marker enters.

## Order of comparison

1. Work on the regular plane, initially with a finite observation horizon and finite placement interval. Take the pilot, placement and source derivatives first. At this order add the effects of placing a single receiver at each possible station. Every trial uses the same stocks throughout passage.
2. Use radii $R,\beta R$ with $\beta=5/4$ and send $R$ to infinity first. One can use the common drive window with band parameter $3R/4$, and stations in $[0.8R,1.45R]$ on the positive horizontal axis. At fixed calendar duration only bounded neighbourhoods of the two detectors can affect them. Near either one, after multiplying the change by $R$, the real term of the local result is translation invariant along the row, with relative factors 1 and $1/\beta$. The same holds for the imaginary input term up to subsequences. To see this, the linear sum in the [retarded argument](../LIMIT.md#what-the-retarded-term-does-to-a-subsequent-experiment) changes by $o(1)$ under a bounded shift of station. The transverse multiplier acquires an extra $O(|k|)$ at zero and the longitudinal projection changes by $O(R^{-3})$. The rescaled neutral prices have the same leading value for all bounded translations. The imaginary coefficients remain bounded.
3. Now let the positive exposure per comparison $g$ decrease to zero with bounded scaled times $t=gn$ and distances $gy$. Prepare the packet centre a fixed scaled time after release. Truncate the interval of incoming and recorded history at fixed scaled times for this step. The transmitter can set two successive free records with the appropriately advanced incoming spectrum on a patch extending beyond the entire finite past cone. The source is outside the pilot's return cone by the preceding limit. All subsequent equations are for the derivative, so the receiver uses the unperturbed incident value. A signal from another receiver would require two placements.
4. Finally increase the available scaled time before and after the pulse. Window the readings smoothly at the ends and take the full pulse moments as these windows expand. This last step removes transients from the two specified comparisons, without assuming that the system damps every transient. The proof holds for each fixed ratio of radii in the common band and permits the local-baseline limit afterwards.

No exchange of these limits or uniform error at a fixed density, drive, exposure or radius is claimed.

## The row propagator

Let $j$ index horizontal rows at height $j\sqrt3/2$. At leading order near one detector, summing the possible horizontal translations of the receiver gives the zero horizontal momentum channel. Write $M=-B_{\rm field}=C_{\rm face}^{\top}U$ and $W=C_{\rm face}^{\top}J$ for the forcing from all seam currents. The triangular Laplacian at zero horizontal momentum has two bonds into each adjacent row. The registered recurrence reduces to
$$
 M_{n+1,j}-2M_{n,j}+M_{n-1,j}
 =2h^2(M_{n,j+1}-2M_{n,j}+M_{n,j-1})+hW_{n,j},\qquad h=1/3 .
$$
A unit incident magnetic amplitude at temporal frequency $g\nu$ and positive row wave number $q$ has
$$
 2\sin(g\nu/2)=2\sqrt2 h\sin(q/2),\quad
 \lambda=8\sin^2(q/2),\qquad
 U_e=e^{iqj_e}(1-e^{iqd_e})/\lambda .
$$
Here the oriented seam connects faces at rows $j_e,j_e+d_e$ with $d_e=0,\pm1$. These formulas follow from $U=C_{\rm face} M/\lambda$. For a causal source use the transform $g\sum_n f_n e^{igzn}$ with $z=\nu+i\xi$, $\xi>0$. Choose the outgoing root $\operatorname{Im}q>0$. The recurrence with a unit site drive has the spatial factor $e^{iq|j|}/(2i\sin q)$ for the operator $f_{j+1}+f_{j-1}-2\cos(q) f_j$. Thus a single current at a seam upstream of the detector contributes
$$
 \widehat M_{j_D}=
 \frac{i e^{iq(j_D-j_e)}}{4h\sin q}
 (1-e^{-iqd_e})\widehat J_e .
$$
The two face signs are essential. For the reversed orientation both the write and its spatial factor reverse. The [independent check](test_packet.py) solves the tridiagonal outgoing equation directly. The finite-calendar comparison in [the replay](packet.py) tests this Green factor using a representative single-link position. It does not approximate the full finite-exposure material evolution.

Take the incoming magnetic amplitude to be $g$ times a fixed profile and divide the recorded magnetic field by $g$. At bounded nonzero $\nu$, $q/g\to \nu/(\sqrt2 h)$ and the incident integrated field tends to $-ih d_e/(\sqrt2\nu)$ times the profile. The current-to-field factor above tends to $-d_e/(4h)$ times the free flight phase. All bounded offsets of the two charged links within the molecule have the same phase in this limit. Their total current is the response of $Q$ in the [local proof](../LIMIT.md#weak-meetings-at-a-constant-rate).

For completeness these multiplier limits give weak convergence on bounded scaled time records. Truncate the outgoing currents after the last possible observation, with the retarded past initialized before receiver activation. Divide each current by $g$. On a bounded exposure interval the sum over seam types and positions of absolute currents in one placed trial is bounded uniformly. The path expansion has finite total variation bounded exponentially in total exposure, each term has at most 48 active contacts at a word, and a single pilot derivative adds at most a polynomial in order. The same argument bounds the tails outside a growing fixed spatial patch by the factorial tail of the number of hops. The local weak-contact limit therefore applies also to the summed current. In the transform, a current's two adjacent Green functions differ by a factor bounded by $|1-e^{iq}|/|\sin q|$ times a constant, also when the detector lies at an endpoint. This is uniformly bounded in a fixed low calendar frequency interval. On the rest of a period at fixed $\xi>0$ it grows at most polynomially in $1/g$ by the dispersion relation. In particular $\sin^2q=(2/h^2)\sin^2(gz/2)[1-\sin^2(gz/2)/(2h^2)]$. Smooth compact scaled-time tests have discrete transforms bounded by $C_m(1+|\nu|)^{-m}$ on $|\nu|\le\pi/g$ by repeated summation by parts. Thus the high calendar frequencies disappear, and ordinary dominated convergence applies in the low interval. The limiting free flight phase translates each response by its scaled distance divided by $c=1/\sqrt6$. One may remove the fixed exponential weight on the finite test interval. The centroid derivative and the array projection use only linear pairings of the change with smooth functions of the blank. They require no convergence of the squared perturbation.

## One band selects the stationary contribution

For the real input change of the cold receiver use $-[Q,[Q,|L\rangle\langle L|]]$ multiplied by $\eta b_x^2/x$, with $x$ the position along the strip. In addition keep any bounded imaginary antisymmetric change divided by $x$. After taking the weak limit, the time dependence of any off-diagonal input entry in the three-dimensional energy basis is $e^{-i(E_a-E_b)t}$. In the linear response to a pilot, this shifts the output spectrum by $E_a-E_b$. This follows directly by inserting the spectral basis into
$$
 i\int_{t_0}^t m(u) e^{-iH(t-u)}
 [Q,e^{-iH(u-t_0)}\rho\, e^{iH(u-t_0)}] e^{iH(t-u)}\,du,
$$
where the known constant in the rotating-frame pilot has been removed. The [retarded replay](causal.py) uses this integral with finite $t_0$. Every nonzero shift has magnitude at least $Y=0.34338\ldots$. The analytic pilot has only positive frequencies, obtained by combining the signed quadratures from matched copies. The width of either band is less than $Y$. Therefore the shifted spectra do not overlap the incident spectrum. The possible homogeneous lines at a transition frequency or zero also miss the band.

To justify increasing the time window, the incident spectrum vanishes through four derivatives at the ends. The free profile decays as $O((1+|t|)^{-6})$. Replacing the integral's lower endpoint by $-\infty$ changes the current by at most a constant times the omitted incident tail, uniformly in the initial phases. Both the free profile and its time-weighted version are integrable. Thus the two detector pairings converge even against bounded oscillatory responses. Their spectral tests are the blank band, its frequency multiple and its first derivative. All annihilate the displaced terms. The initial imaginary matrix has zero diagonal in the real energy basis. It drops out for every subsequential value. No sequential measurement or averaging over different receiver ages is needed.

Only the low-to-middle transfer remains. At frequency $\nu$ the sum of the two parallel currents per comparison, divided by $g$, has derivative
$$
 \frac{4^2 \nu^2}{\kappa}\frac{\eta b_x^2}{x}
 C(\nu)\, U_e ,
$$
where $C(\nu)$ is defined by the [two lines](../NOTE.md#the-second-line-matters). Since $b_y=(\sqrt3/2)d_e$, the rotation mean of $b_x^2 d_e^2$ is $1/6$. Combining the two field factors gives the relative transmitted change
$$
 \frac{i\nu}{x}\frac{\sqrt2\,4^2\eta}{48\kappa}C(\nu).
$$
Without the source, use the blank susceptibility and $\langle d_e^2\rangle=2/3$ instead. The [time and angle comparisons](NOTE.md#what-survives-passage) use these relative changes. They refer to an optical signal in this specified material and calendar.
