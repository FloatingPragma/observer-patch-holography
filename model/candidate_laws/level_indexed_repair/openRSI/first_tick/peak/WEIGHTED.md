# The peak bound with a second possible payment

**PC-005056.** Use the [first-tick proof](README.md#conditioning-on-a-path-of-last-departures). There are at most d states before exit. The exit may have several kinds and destinations. Condition on a last-departure path of k distinct states, including the final exit edge, and write $p_j$ for the conditional probability of exiting on use j. For integers $N>k$, $J<N$, put

$$
 m=N-k,\qquad r=\max(1,\lfloor d/m\rfloor),\qquad
 M_r(\theta)=\left(\frac{r+\theta}{r+1}\right)^{r+1}.
$$

Then for every $0\le\theta\le1$,

$$
 p_N+\theta p_J\le M_r(\theta).
$$

The bound also holds for any larger integer r, because $(1-t/h)^h$ is increasing in h for $0\le t\le1$ and $h\ge2$. One may take J to be the most likely earlier time on this particular path. When $N>d$ one can use $\max(1,\lfloor d/(N-d)\rfloor)$ on every path. This improves the [earlier weighted estimate](../SHARP.md#a-finite-weighted-bound) when the desired time lies several uses beyond the number of available states.

## Proof

As in the [peak theorem](README.md), the conditional exit time has generating function $z^kG(z)/G(1)$. Assume strictly positive transitions and strictly positive exit probabilities. For a fixed path of positive probability the general case follows by a limit whenever exits occur almost surely. All applications below can instead approximate the original device first and pass to the limit in the unconditioned probabilities of finite words.

The peak theorem gives $p_N\le c_r=M_r(0)$. If $p_J\le M'_r(0)=(r/(r+1))^r$, the tangent inequality proves the claim. Since $M'_r(0)>1/e$ and each positive excess has conditional probability below $1/e$, it remains to treat $J=k$ with $1/G(1)>1/e$.

Use $\lambda,u,R$ from [the small jumps and the jump of size m](README.md#the-small-jumps-and-the-jump-of-size-m). Here $\lambda\le\log G(1)<1$ and

$$
 p_N+\theta p_k=(u+R+\theta)/G(1).
$$

**Small jumps with $\lambda<1/5$.** In [the cycle argument](CYCLES.md#combining-the-costs), $u+R\le a+t$ and $1/G(1)\le e^{-2t}(1-a/r)^r$. Apply the arithmetic-geometric mean inequality to r copies of $1-a/r$ and one copy of $a+t+\theta$. The resulting bound is

$$
 e^{-2t} M_r(t+\theta)\le M_r(\theta).
$$

Indeed the logarithmic derivative of $M_r$ at any nonnegative argument is at most $(r+1)/r\le2$.

**Intermediate sum $1/5\le\lambda<1$.** Set $A=\lambda^2/2$. As in [the intermediate estimate](README.md#intermediate-sum), $R\le A$ and the repeated-walk inequality gives

$$
 p_N+\theta p_k\le
 e^{-\lambda}(1-u/(r+1))^{r+1}(u+A+\theta)
 \le e^{-\lambda} M_{r+1}(A+\theta).
$$

The last step again uses the arithmetic-geometric mean inequality. Divide by $M_r(\theta)$. The logarithmic derivative of the ratio with respect to $\theta$ has the sign of

$$
 (r+2)(r+\theta)-(r+1)(r+1+A+\theta)
 =\theta-1-(r+1)A\le0.
$$

At zero the ratio is below one by the same intermediate estimate. This proves the weighted bound.

## Sharpness for an early payment at d

For $1\le g\le d$ take $N=d+g$, $J=d$ and $r=\lfloor d/g\rfloor$. On the [successive blocks of g states](README.md#attaining-the-value), set the probability of repeating a block to $u=(1-\theta)/(r+1)$. A final chain accounts for the remaining $d-rg$ states. There is one ordered last-departure path. No repeats gives J and one repeat gives N. The expected payment is

$$
 (1-u)^r(\theta+r u)=M_r(\theta).
$$

The [finite checks](weighted.py) include a propagation of the two probabilities for these clocks.
