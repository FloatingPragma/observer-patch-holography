# How far did the magnetic observers pool their readings?

**With any fixed number of neighbour rounds the adjacent-face variance loses its inverse-range term.** At depths 1, 8 and 16, every reading at comparison 16 is exactly zero in the source contrast. At 334 and 392 the response is positive and agrees with a fifth-power falloff. Even at depth 16 it is below 0.0018% of the [full inverse survey](../dual/survey.py) in these late comparisons. Each instrument uses its own measured blank gain.

[Design](DESIGN.md) · [Records](readings.json) · [Replay](compare.py) · [Independent tests](test_local_filter.py)

## Observer comparison

Use the same six source directions, two orders of a lower and a colour with the same compensators, and plateau schedule as the [retarded comparison](../../ASYMPTOTIC.md). Work in its regular-plane units. On each prepared copy the faces read their real magnetic flux divided by $\kappa=18$ at the appointed field comparison. Starting with zero, add the reading divided by nine each round to one third of the previous estimate here and one ninth of each of its six neighbours' estimates. The rounds combine recorded numbers after the event. They add no field evolution. At depth $m$ each face uses records within $m-1$ steps. Compare its estimate with the estimate one face pitch away along direction $b$.

With $L$ the positive triangular Laplacian, $P=I-L/9$ and $f_m=I-P^m$, the estimated field is $p_m(L)\Phi/\kappa$ where $p_m=\sum_{j=0}^{m-1}P^j/9$ and $L p_m=f_m$. Thus the filter relative to inverse reconstruction is $f_m$. The difference kills the constant mode.

Use the earlier [magnetic covariance experiment](../dual/records.py) in the zero-harmonic limit. Denote the isolated blank variance of this difference by $V_m$. Take high minus low variance per source work gap and per unit source exposure rate, divided by $V_m$. For source write magnitude $Q=4$ and averaged source direction $a$ this is

$$
 B_m(b)=\frac{4Q^2}{V_m}\sum_n w_n
           \left\langle D_m(n)Y_m(n)\right\rangle_a .
$$

Here $w_n$ is the common exposure weight at lag $n$. Write $D_m+iY_m$ for the transverse kernel with multiplier $e^{in\theta} f_m(\lambda)G(\lambda)$ and one face difference at each end, where
$G=1/(36\lambda\Omega)$, $\Omega=\sqrt{\lambda(1-\lambda/36)}$ and $\cos\theta=1-\lambda/18$. Only one filter enters the cross kernel. The blank has multiplier $f_m^2G$ between two copies of the same receiving difference.

The two kernels obey the homogeneous face recurrence with update $2I-L/9$. The imaginary part starts at zero. Before the end differences its first comparison is exactly $p_m(L)\delta_0/108$ since $\sin\theta=\Omega/3$. Thus it has support at most $m+n-2$ at lag $n\ge1$. At separation 42 or greater the end differences leave at least 40 steps, while $m+n-2\le30$ in the early test. A nonzero equal-time covariance cannot produce a signal then. The full inverse uses records beyond this neighbourhood.

## Why the leading power is five

Hold $m$ fixed and take the [smooth band limit](../../ASYMPTOTIC.md#3-why-a-smooth-finite-window-keeps-the-continuum-coefficient) at fixed response order. Before contact the product vanishes, so the same smooth early cutoff is allowed. The product is half the imaginary part of a square with positive-frequency **sums**. The sum of two mode angles is at most $2\pi/3$, excluding every nonzero alias at leading order. In the zero alias the smooth transform localizes both wave numbers to order $1/R$. The extra multiplier $f_m(\lambda)=m\gamma |k|^2/9+O_m(|k|^4)$ with $\gamma=3/2$ changes each kernel's scale from $R^{-1}$ to $R^{-3}$. The lag sum contributes one power of $R$. The Schwartz majorant in the linked proof absorbs the extra powers and bounded offsets.

For the coefficient use the [scalar transform](../../../../../row_27/phase_source/stationary/medium/LIMIT.md) twice differentiated along $a,b$. Put $t=cn/R$, $g=\sqrt{1-(t+i0)^2}$, $x=b\cdot N$ and $l=(a\cdot N)x$ for separation direction $N$. Up to an overall sign the leading kernel inside the smooth product is

$$
 \frac{K\gamma m}{9R^3}\left[(a\cdot b)g^{-3}-3l g^{-5}\right].
$$

Square before removing the common regulator. For the window equal to one near the front, the integrals of the imaginary parts of $g^{-6},g^{-8},g^{-10}$ are $3\pi/16,5\pi/32,35\pi/256$, respectively. Indeed the order $j$ pole contributes $\pi\binom{2j-2}{j-1}/(2\cdot4^{j-1})$ by differentiating the weight $1/(2\sqrt{1-u})$ at $u=1-t^2=0$. Averaging $(a\cdot b)^2,(a\cdot b)l,l^2$ gives $1/2,x^2/2,x^2/2$. Therefore

$$
 B_m(b)=\frac{Q^2\pi(K\gamma m/9)^2}{256c V_m R^5}(48+75x^2)+o_m(R^{-5}).
$$

| Depth | Blank variance | Opposite-pair mean divided by leading prediction | Largest individual fraction of full late response |
|---|---:|---:|---:|
| 1 | 0.00201152 | 0.99964–1.00391 | $1.493\times10^{-7}$ |
| 8 | 0.00399249 | 1.00101–1.00510 | $4.822\times10^{-6}$ |
| 16 | 0.00430121 | 1.00179–1.00710 | $1.794\times10^{-5}$ |

The bounds round outwards across 42–55 pitches, both late waits and both covariance regulators. The tests compare direct Fourier sums to the real-space filter and reproduce the independent 12 by 12 magnetic counters at lags 1 and 9. These are simulated means. The small signals have no finite-shot error certificate. This fixed-depth result leaves open growing neighbourhoods, the physical meaning of a variance ruler and a freely moving mass.

From RER run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.local
python -B -m "$p.compare" --verify
python -B -m pytest -q -p no:cacheprovider -W error model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/cold/local
~~~
