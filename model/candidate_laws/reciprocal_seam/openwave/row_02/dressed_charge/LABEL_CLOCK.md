# Does the registered negative charge keep its label on a free clock?

The [two signed readers](../../row_11/echo/registration/README.md) agree on a cycle label immediately after delivery. Insert one free field comparison at the source. The predicted fraction retaining the label drops to **0.960423**. Waiting instead at the receiver gives **0.950705**. Each of the three labels has the same passive energy distribution within a station. The charge remains at its holder during the wait. The field can distinguish the three positions in the cycle.

These are probabilities and simulated counts on coherent copies. The archive supplies the contacts. The [sharp Collider replay](../../row_11/echo/PASSIVE.md) supplies a check on the common link. The [calculation](label_clock.py) and [tests](test_label_clock.py) use the signed tours and the [independent exchange readings](../../row_11/echo/HAND.md).

## One charge, two readings

Use footprint 79044096602096 on 20261203-electric-seams-v1/level202-r7904, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac. Addresses are offsets from the [tour base](../../row_11/echo/tours.json). At the source use 1365534112, 1365534656 and 1365534032 in that order. Delivery maps them respectively to 1365534480, 1365534560 and 1365534160. Keep the two faces 4096602096 and 4096602337 active on the eleven enrolled links. The six full words include the compensating references.

Choose a source position uniformly. Prepare its negative lower with the printed electric translation $E_j$ of a common [c5 opening](PATH_CLOCK.md) and zero magnetic mean. Apply the registered source analyser, deliver the full word and apply the receiver analyser. Insert $n$ free c4 steps either just before or just after delivery. Each participant counts its own committed field comparisons. Take $h=1/3$, $\kappa=18$ and zero extra linear phase. Exchanges translate the electric word without changing the residual field. During the wait leave the position unread and the field intact. Use fresh copies for each duration.

Bypass each cycle to calibrate its three shuffled leads at phases $-2/9$ and $-1/6$ respectively. Keep the orientation of the booked cycle $j\mapsto j+1$. Its tag $k$ has components $v_{jk}=\omega^{-jk}/\sqrt3$ with $\omega=e^{2\pi i/3}$. If $P,Q$ are the calibrated responses with rows indexed by tag, the observed port pairs have law $J=P^T T Q/3$. The uniform input leaves a tag mixture at each first port. Inverting gives the tag transition matrix $T$. Every port counts. A noisy single port does not assign a pure tag.

| Waiting station | Records | Same tag | Add 1 | Add 2 |
|---|---:|---:|---:|---:|
| Either | 0 | 1 | 0 | 0 |
| Source | 1 | 0.960423 | 0.022129 | 0.017448 |
| Receiver | 1 | 0.950705 | 0.029962 | 0.019333 |
| Source | 3 | 0.825686 | 0.112351 | 0.061964 |
| Receiver | 3 | 0.820070 | 0.117950 | 0.061981 |
| Source | 36 | 0.150598 | 0.722715 | 0.126687 |
| Receiver | 36 | 0.185798 | 0.174958 | 0.639244 |

The changed law applies the inverse field step at every free comparison, preserving the exchange routes, field alphabet and spatial symmetry. Both pilots stay fixed. At 36 comparisons the last two columns interchange. Counting only agreements would miss the change.

## What the clock can weigh

Write $C$ for the two oriented face columns. The tour circulations divided by 3 and 4 give $C^TC$ with diagonal 6 and off-diagonal $-1$. For each eigenpair $(V_\lambda,\lambda)$, $\lambda=5,7$, put
$$
d_{j\lambda}=E_j C V_\lambda/\sqrt\lambda,\quad
\theta_\lambda=\arccos(1-\lambda/18),\quad
a_{j\lambda}=d_{j\lambda}/\sqrt{2\kappa\sin(\theta_\lambda)/h},\quad
G_j=(\|E_j\|^2-\|d_j\|^2)/(2\kappa).
$$
Use unit eigenvectors. The [field calculation](path_clock.py) takes the same quadrature for each displacement in a given mode. Relative to the free vacuum, a branch displaces by $a_j$, rotates by $-n\theta$, then removes $a_j$ in the comparison frame. It ends at $z_j=a_j(e^{-in\theta}-1)$. The displacement product contributes phase $-\sum_\lambda a_{j\lambda}^2\sin(n\theta_\lambda)$. Its vacuum amplitude including the longitudinal phase is
$$
f_j(n)=\exp\left[-inhG_j+\sum_\lambda a_{j\lambda}^2(e^{-in\theta_\lambda}-1)\right].
$$
The overlaps $K_{ij}=\langle\mathrm{out}_j|\mathrm{out}_i\rangle=f_i\bar f_j\exp(z_j^\dagger z_i)$ multiply the position coherences. Thus $T_{k\ell}=\sum_{ij}K_{ij}\omega^{(\ell-k)(i-j)}/9$. The code also factors $K$ into diagonal channel operators and runs the original two analysers on all inputs. The tests propagate the two electric and magnetic steps independently and shuffle both readers in all 36 ways.

On separate copies supply a coherent tag and compare the waiting arm with the same tag delivered against the free vacuum reference. Two Ramsey settings give plus probabilities $(1+\Re A_k)/2$ and $(1+\Im A_k)/2$, with all orthogonal remnants included. The [holder proof](../../row_11/echo/PASSIVE.md) makes the matched matrix diagonal in position. Therefore $A_k=\sum_j |v_{jk}|^2 f_j=\sum_j f_j/3$ for **every** $k$. This controlled comparison requires a phase reference in addition to the signed port readers.

Expand each exponential. For every tag choose $j$ uniformly and independent Poisson numbers $m_\lambda$ of means $a_{j\lambda}^2$ conditional on $j$. The entire spectrum on the printed oscillator branch is
$$
G_j+\sum_\lambda m_\lambda\theta_\lambda/h.
$$
The mode spacings are 2.291359 and 2.739998. The offsets are $(137/630,263/630,22/45)$ at the source and $(319/1260,125/252,499/1260)$ at the receiver. The three respective tag means are all 1.135123 at the source and all 1.221089 at the receiver. Integer records resolve phases modulo $2\pi$, hence energies modulo $2\pi/h$. The branch and the common vacuum subtraction are conventions. None of the tags singles out an electron rest energy. The result concerns this passive aperture and leaves other matter dynamics open.

There is no exact revival at positive count. Each pair differs in at least one mode. Neither multiplier $e^{i\theta_\lambda}$ is a root of unity since its sum with its inverse is a rational noninteger ($13/9$ or $11/9$). A rational algebraic integer is integral. Thus $|K_{ij}|=\exp(-\|z_i-z_j\|^2/2)<1$ for $i\ne j$. The time average of every entry tends to $1/3$. Indeed each cross term is a continuous periodic function of the two rotation angles times $e^{-inh(G_i-G_j)}$. Approximate that function uniformly by trigonometric polynomials. Every product of integer powers of the mode multipliers is algebraic, whereas $e^{ih(G_i-G_j)}$ is transcendental by [Lindemann's theorem](../../row_11/echo/registration/README.md#can-whole-turns-hide-the-difference). Each resulting geometric sum divided by its length tends to zero. This argument permits near revivals.

## Independent detector and resolution

On separate localized copies compare the link 1365534112 to 1365534480 at one count. Subtract the known initial translation for that launch. The sharp replay gives residual means $(5/3,2/3,0)$ and $(1,1/3,-1/3)$ in electric thirds. The linear c4 step carries those means to the displaced preparation. Its stationary c5 link variance is 7.580114. Cauchy applied at each detector outcome bounds $|K_{ij}|$ by the integral of the square root of the product of the two densities. For equal Gaussian variance $s^2$ this gives $\exp[-(\mu_i-\mu_j)^2/(8s^2)]$. Averaging over the nine entries bounds survival by 0.984793 and 0.990334.

Even a binary comparison at each pair's predicted midpoint suffices. If the two above-threshold probabilities differ by $D$, the overlap is at most $\sqrt{1-D^2}$ by Cauchy on the two square-root probability vectors. Subtract twice the frequency radius from each observed absolute difference, flooring at zero. The seeded binary readings alone give survival upper bounds 0.99051 and 0.99403 without fitting phases.

Each setting uses $2^{22}$ independent simulated trials, seed 79044096602097. The [registration score](../../row_11/echo/registration/README.md#resolution) uses the indicator for each cyclic shift. For 6 pilot frequencies, 12 link frequencies and 10 panels of 3 scores and 6 Ramsey frequencies, use $r=\sqrt{\log(216/0.01)/(2\cdot2^{22})}$. Hoeffding and a union bound give 99% simultaneous coverage. Both pilot gaps exceed $2r$. Conditioning on independent pilots gives score radius $3r$ times the fitted score range, including $2r$ for pilot error. The quadrature radius is $2r$. One-step survival intervals are [0.95675, 0.96447] and [0.94707, 0.95478]. These bounds cover simulated sampling alone. Persistent labels on this apparatus would require unit survival. Reproducing that outcome with the calibrated settings would contradict the delayed prediction.

Run at the repository root. The JSON includes the raw counts and all three tag quadratures.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -W error -m "$pkg.label_clock"
python -B -W error -m unittest "$pkg.test_label_clock"
~~~
