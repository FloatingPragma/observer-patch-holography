# How long can a finite source pay for the measured impulse?

**The actual seven-face emitter has a positive cumulative cost even allowing reabsorption.** On a blank regular chart, let A enable its [booked contacts](../RATE.md) independently with probability $p$ on each of $T$ paired c6 records. Leave the exterior free until this source window ends. For $0\le p\le1/128$, the expected increase of the conserved field quadratic in comparison units is at least $pT/9$ for the inverse ticket and $5pT/18$ for the fair choice of $+1,-2$. The bound holds separately for red and blue. It applies on the plane and on a square axial torus of period $L>T+2$ large enough to contain the instrument. No assumption about adding the costs of successive pulses enters.

[Two-exit identities](../../NOTE.md) · [Settings](../light/NOTE.md) · [Scalar proof](Budget.lean) · [Numerical checks](read.py) · [Readings](readings.json) · [Tests](test_budget.py)

## Clock and energy

A finite account supplying at most $B$ mean work between decoupled endpoints, with no other energy available, requires $wpT\le B$ if the lower bound per expected activation is $w>0$. Thus $T\le B/(wp)$ at fixed positive $p$. The same conclusion holds with a measured lower bound on cumulative net outflow instead of stored field work. For these gates the bound below concerns the entire field immediately before B interrogates it. No optical pilot, other powering process or terminal field eraser is included. If only the red-minus-blue **difference** of bills is known, this inequality cannot be applied to that difference.

The fixed packet and finite supports require $T\ge R-O(1)$ for even one nonzero response at horizontal distance $R$, by the c2 cone. The [all-age theorem](../AXIS.md) takes the derivative at zero rate first. It therefore predicts a slope which a finite account cannot maintain as a fixed small positive rate over arbitrarily long histories. This also follows at first order from the **absolute** blank bills. Their derivatives are $T$ times the one-activation costs below, with no assertion that this identity holds at positive rate.

| Sender | Red on blank | Blue on blank | Lower bound per expected activation |
|---|---:|---:|---:|
| Inverse | 1.58388 | 1.19610 | 1/9 |
| Fair mixture | 4.15360 | 3.57193 | 5/18 |

All numbers use $h=1/3$, $\kappa=18$, in units $h/(2\kappa)$ times the conserved quadratic. Both exits of every operation enter. The lower bound is cumulative. An individual encounter can return work through the cross term with the incident field.

## Derivation with returning radiation

Let $s$ be the lottery mean of $w_j^2$ with $w_j=4|j|$, hence 16 or 40. The spatial shape is $f=(8I-H)\delta_0$ with triangular Laplacian $H$ and $\|Cf\|^2=24$ for seam boundary $C$. Retain each fresh selector, order and reset record as an unused auxiliary system. Including the compensating order reset, the contact is a matrix of multipliers of the single magnetic coordinate $f^\top B$. It adds a Hermitian current times $Cf$ to the electric operators and leaves $B$ unchanged. Equivalently differentiate the full unitary in that coordinate. With normalized angle $\alpha=w_j f^\top B/\kappa$, the occupied column $y$ gives current mean $iw_j y^\dagger\partial_\alpha y$ and second moment $w_j^2\|\partial_\alpha y\|^2$. The second identity uses unitarity before tracing either exit. The [column calculation](../../mixed/NOTE.md) gives
$$
 |\text{mean}|\le w_j/2,\qquad
 \text{second moment}=\tfrac12 w_j^2(1\pm\sin h)\ge w_j^2/3 .
$$
These are operator bounds for arbitrary incoming fields. On blank the symmetrized cross term with the electric momentum completed by the shear vanishes since the ground wavefunction is real in those canonical coordinates. Averaging the second moment over the chosen gateway gives the first two columns above after multiplication by $24h/(2\kappa)=2/9$.

Pull every kick back to the initial Hilbert space by the preceding operations. Write $v_j$ for this current acting on the initial unit vector, purifying if necessary. Project onto the initial state of the fresh controls at step $j$, obtaining $a_j$, and put $d_j=v_j-a_j$. The projection compresses to the conditional current averaged over the independent fresh lotteries. The earlier history may be entangled. Since no earlier kick acts on these fresh registers, $d_j$ is orthogonal to **every** earlier $d_i$. Later predictable terms may still cancel earlier radiation. For $P=spT$ the column bounds give
$$
 \sum_j\|a_j\|^2\le T p^2 s/4\le P/512,\qquad
 \sum_j\|d_j\|^2\ge P/3-P/512 .
$$
The factor $p^2$ comes from squaring the compressed mean including the idle choice. Fresh controls and no reuse of their output beyond the prescribed reset matter here.

Write $\lambda=6-2\cos k_1-2\cos k_2-2\cos(k_1-k_2)$ and $\omega=2\arcsin(\sqrt\lambda/6)$. Define
$$
 \mathcal Q(v)=\left\langle
 \frac{\lambda(8-\lambda)^2}{24}
 \left\|\sum_{j=1}^T e^{ij\omega}v_j\right\|^2
 \right\rangle_k .
$$
The average is normalized over reciprocal space. The mean final energy above blank is **exactly** $(2/9)\mathcal Q(v)$. Indeed each normal annihilator evolves by free rotation plus its linear change from each pulled-back electric kick. The initial annihilator kills the blank. In the squared norm of the final vector the per-mode cost of a unit electric kick is $h\lambda|\widehat f|^2/(2\kappa)$ from the conserved quadratic. This fixes the weight, whose normalized average is one. Complex conjugating the phase convention gives the same bound. Orthogonality gives $\mathcal Q(d)=\sum\|d_j\|^2$. No such orthogonality is assumed for $a$.

### A uniform estimate for the predictable terms

We claim $\mathcal Q(a)\le68\sum_j\|a_j\|^2$. On the plane push the weighted measure forward by $\omega$. Set $z=\sqrt{9-\lambda}$, $l=(1-z)^2/4$, $u=(1+z)^2/4$, $c=\cos(k_1/2)$. The [coarea substitution](../NOTE.md#independent-finite-distance-calculation) gives the unweighted density in $\lambda$ as
$$
 \frac{1}{4\pi^2}\int_{l<c^2<\min(1,u)}
 \frac{dk_1}{\sqrt{(c^2-l)(u-c^2)}}\le
 \frac{1}{4\pi\sqrt{l|u-1|}},\qquad 0<k_1<\pi .
$$
Use $c^2=l+(\min(1,u)-l)\sin^2 x$ to bound the remaining denominator from below. Multiplying by the weight and $2\pi\,d\lambda/d\omega\le12\pi\sqrt\lambda$ bounds the density relative to $d\omega/(2\pi)$ by
$$
 \tfrac12[(3-z)(1+z)]^{3/2}(3+z)\sqrt{|z^2-1|}
 \le24\sqrt8<68.
$$
The isolated singular level has zero measure. On the torus add the nonnegative reversed-frequency integrand. Their sum uses only $\cos((i-j)\omega)$, a polynomial of degree at most $T-1$ in $\lambda$. Including the weight gives coordinate degree at most $T+2$, so this average equals the plane average exactly for $L>T+2$. The positive and negative frequency intervals overlap only at zero. The same density bound followed by Parseval proves the claim on both domains.

Now $\mathcal Q(v)\ge\mathcal Q(d)/2-\mathcal Q(a)\ge P/32$, by the triangle inequality and the two estimates. Multiplication by $2/9$ gives the stated floors. The [Lean file](Budget.lean) checks the final scalar inequalities and clock bound. The column, spectral and Hilbert-space derivations are analytical. This proves a lower bound with a blank input and the specified dilute independent drive. It makes no claim for arbitrary feedback, a fixed small recurring torus or a closed matter source with a different gate.

## One pulse can still give an inverse-square comparison

Draw exactly one emission uniformly in the last $4R$ records. The [hard-window estimate](../../ASYMPTOTICS.md#horizontal-window-theorem) gives $O(R^{-3})$ mean impulse after the divisor $4R$. Multiplying the stationary amplitudes there by $(8-\lambda)^2$ for the two shaped contacts only changes the smooth weights. The same argument works for a smooth distribution over a window of width proportional to $R$ inside the early cone. This conclusion concerns a single draw or the first rate coefficient. A bound on energy alone is **insufficient** to exclude an inverse-square impulse in a timed experiment.

For example, A emits once. Set $k=\pi/6$, let $\omega$ be its frequency on the horizontal low branch, and $t=1/\omega'(k)$. B looks at one of the fifteen consecutive lags starting at $\lfloor tR\rfloor$. For $n=tR+O(1)$ the [two-dimensional stationary phase calculation](../../ASYMPTOTICS.md#why-differencing-the-fluence-is-legitimate) gives
$$
 R^2 X_n =
 Q B(t)(8-\lambda(k))^4
 \operatorname{Re}\!\left[e^{2i(n\omega-Rk)}J(k)\right]+o(1).
$$
Here $B(t)>0$, $Q<0$ for the inverse source, and $J(k)=\sum_z q_z e^{-2ik x_z}$ is the packet score with horizontal offsets $x_z$. The nonoscillating term cancels by $\sum q_z=0$. The stationary point moves by $O(R^{-1})$ over these lags, giving $o(1)$ change to the phase evaluated at $k$. The [integer packet calculation](read.py) gives zero real part by reflection and
$$
 \operatorname{Im}J(\pi/6)=-818226/7311455-(94500/1462291)\sqrt3.
$$
Since $15=\lceil\pi/\omega\rceil$, successive doubled phases cover the circle with largest gap at most $2\omega$. The predicted best and opposite lags thus have leading projections at least $|J|\cos\omega$ in magnitude and opposite signs. This proves both signs at order $R^{-2}$ for sufficiently large horizontal ranges with fixed expenditure. Mixing the two appointments can even fix a smaller leading coefficient, but this selects the strength through the detector schedule.

The [receipt](readings.json) gives every candidate lag, with indices chosen by the leading phase before reading the response. At 32, 64, 128 and 192 pitches the predicted inward choices all move inward. Only the first range gives the opposite sign at the other choice. Finite corrections near the first front are significant. The uniformly drawn $4R$ comparisons instead give $R^3$ times the mean between −0.0000232 and −0.0000227. A timed response to a travelling disturbance and sustained acceleration of a freely released observer are separate measurements.

From RER with the Collider checkout nearby run

~~~sh
export PYTHONPATH="$PWD/../large-defect-collider:$PWD"
p=model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.optical_mass.gateway.active.flower.budget
d=$(printf %s "$p" | tr . /)
python3 -B -W error -m "$p.read" --verify
python3 -B -W error -m pytest -q -p no:cacheprovider "$d"
file="$PWD/$d/Budget.lean"
(cd Lean && lake env lean -DwarningAsError=true "$file")
~~~
