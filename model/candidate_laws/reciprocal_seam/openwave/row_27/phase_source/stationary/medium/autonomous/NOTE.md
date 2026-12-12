# A cold receiver can slow a wave without renewing its stocks

**The two-order pair has the wrong sign. The same 90-word component used at the source gives the opposite answer.** Its lowest mode has a weak line to a middle mode. The middle mode has a much stronger line to a nearby higher mode. The remote exchange changes the balance of these two contributions. An oscillating pilot then sees a larger electric susceptibility. A constant gradient gives exactly zero current.

[Derivation of the order of limits](LIMIT.md) · [Replay](response.py) · [Measured comparisons and predictions](readings.json) · [Tests](test_persistent_response.py)

## The observer comparison

Keep the [source and work contrast](../dynamic/NOTE.md#one-source-one-contact-at-each-exterior-station) at A. Both A and receiver B use the [same neutral inventory and 90 opening words](../../../../../row_26/vacuum_release/retarded/clock_pair/shield/band/NOTE.md). Use the regular plane with the minimum longitudinal fields, c5 transverse blank and paired c3 comparisons. At A compare the highest colour-uniform mode to the mixture of low and middle with identical sharp opening probabilities. The drive is the same smooth opening of all contacts. Higher minus reference work and charge-changing work both equal $s-1=0.686764646$ where $F=0.960514178$ and $s=\sqrt{1+2F^2}$.

Prepare B in the **lowest** eigenmode of its isolated resonant component before the source starts. Keep B parked until the scheduled late comparison. From then on open every incident exchange at a fixed positive exposure $g$ per field comparison. Keep the field advancing. There is no replacement of stocks during passage, sign reversal, phase correction, tuning of separate apertures or cancellation against a second route. The positive rate and opening time are supplied. Passivity means ground preparation within this resonant component. There is no claim of global equilibrium on the whole law.

On separate copies B reads the two ordinary exchange parities and their product. The charged bonds are parallel on contacts $(2,3)$ and $(0,1)$. The product can be recorded jointly since they are disjoint. The first parity connects charge sectors 0 and 1, the second connects 1 and 2, their product connects 0 and 2. No address is measured beforehand. The [tests](test_persistent_response.py) check every opening word. Divide each change by the corresponding isolated blank mean, including its vacuum visibility. The derivative is in the weak source rate $\epsilon$ at zero. For dual direction $b$ and separation $RN$ the three leading changes are
$$
 -\frac{\eta(b\cdot N)^2}{R}(1,1,4),\qquad
 \eta=\frac{4^4\pi K^2}{4c}(s-1)=0.00146904855.
$$

The [finite replay](readings.json) includes all cross prices on both 16-owner inventories, all six source and six receiver rotations independently, two waits and five positions. The ratios of orientation means to the three predictions range from **0.99821 to 1.00008**. This measures the source dependence of the three comparisons. The extension to passage of a pilot uses the [history argument](LIMIT.md) and its order of limits.

## The second line matters

In the three uniform sectors the isolated exchange generator and the electric phase generator are
$$
 H=\begin{pmatrix}
 17&-F/2&0\\-F/2&16&-F/2\\0&-F/2&17
 \end{pmatrix},\qquad Q=\operatorname{diag}(-1,0,1).
$$
The energy gaps low to middle and middle to high are $X=(s+1)/2$ and $Y=(s-1)/2$. Their squared matrix elements of $Q$ are $a=(1-1/s)/2=0.20357453$ and $1-a=0.79642547$. The low to high matrix element vanishes. Average over the pilot's starting delay after release to isolate the stationary response. For this comparison the leading source change acts as an effective transfer of weight $2a\eta(b\cdot N)^2/R$ from low to middle. The transfer describes derivatives of exchange and current readings. It does not count newly created excitations.

For angular frequency $\nu$ per unit exchange exposure let $f_x(\nu)=x/(x^2-\nu^2)$. After dividing by $\eta(b\cdot N)^2/R$, the change of the electric susceptibility is
$$
 C(\nu)=4a\left[(1-a) f_Y(\nu)-2a f_X(\nu)\right].
$$
There is a loss on the original line because both of its populations change. The new contribution wins because $Y<X$ and $1-a>2a$. Throughout $0\le\nu<Y$ both $C$ and $C+\nu C'$ are positive. At zero frequency these are limits **after** dividing the current by frequency squared.

| Frequency | $C$ | $C+\nu C'$ | Two-order control $C$ |
|---:|---:|---:|---:|
| 0 | 1.64185 | 1.64185 | −0.52055 |
| 0.05 | 1.68242 | 1.76533 | −0.52197 |
| 0.10 | 1.81549 | 2.19520 | −0.52626 |
| 0.20 | 2.60589 | 5.52936 | −0.54415 |

The [full calculation](response.py) keeps coherences inside degenerate energy spaces of all 90 words. A separate check solves the driven equations in the original three-sector basis, retaining both explicit and induced currents. With only two orders in the cold receiver the same calculation gives $-f_F/2$. Varying the passive preparation also matters. On all 90 words numerical Gibbs mixtures with inverse projected exchange energy 10 give positive changes on both columns at the four frequencies. At inverse energy 1 all four phase changes reverse. The group response changes sign within this sample. These extra controls use numerical energy blocks, with eigenvalues separated by less than $10^{-8}$ grouped together.

## What would be slower?

A local detector can measure the outgoing current at the pilot frequency using two quadratures. For an optical interpretation take a dilute population of these stationary receivers, uniformly rotated. First vary the probability $\rho$ per **face** of placing one before the experiment. There is no rate of renewing the receivers. In the limit of [the calculation](LIMIT.md), at fixed $\nu$ below the first relevant line, the mixed derivative of the index is
$$
 -\frac{\delta v_{\rm phase}}{c}\sim
 \frac{D(\nu)}{g R}\,[1+2(n\cdot N)^2],\qquad
 D(\nu)=\frac{h\,4^2\eta C(\nu)}{16\kappa\gamma}.
$$
Here $\delta$ denotes the high-minus-reference derivative per unit $\rho\epsilon$, $n$ is the incident normal, $h=1/3$, $\kappa=18$, $\gamma=3/2$ and $c=1/\sqrt6$ face pitches per comparison. The group delay uses $D+\nu D'$. At $\nu=0.1$ the two coefficients are $3.29265\times10^{-5}$ and $3.98131\times10^{-5}$. Their common low-frequency limit is $2.97773\times10^{-5}$. The $1/g$ is the inverse energy scale of a slowly responding receiver. These are derivatives at zero density and drive, with no assertion at fixed density as $g$ decreases.

The [packet calculation](flight/NOTE.md) propagates the pilot through a thin row of these receivers. The [local clock test](clock/NOTE.md) measures how the material lines respond on the same hand. The [earlier flight](../dynamic/pilot/NOTE.md) used renewed pairs. Connecting this susceptibility to gravitational readings still needs the exterior population and clock calibration. The response changes with the material even when source and comparison clock stay fixed.

Run from RER with NumPy, SciPy and SymPy available.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.medium.autonomous
python3 -B -m "$m.response" --verify
python3 -B -m pytest -q -p no:cacheprovider -W error "${m//.//}"
~~~
