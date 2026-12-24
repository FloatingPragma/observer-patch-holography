# Two unequal log gaps at the first addition

**2a · Observer measurements.** This is a calculation on the original [Return Vote](../README.md) with ideal independent proposals. Given the signed commands $p,q$ at the first local addition on a pentagon, there is a faithful reference distribution for the last question. The complete twelve-direction probabilities fix its representation. For unequal commands it has two logarithmic gaps with irrational ratio. Equal commands give just one gap. The final law remains open.

## The missing second addition

For the preparation and target addresses see the [plan](PLAN.md). Sum out each of the two intervening commands $u,v$ in the [five-contact vote](../A3.md). The single-step kernel is proportional to $1+p\cdot u$. Summing two steps gives $1+p\cdot x/3$ by the second moment. With $t=p\cdot q$ the predicted final direction therefore has law

$$
 \Pr(x\mid p,q)=\frac{(1+p\cdot x/3)(1+q\cdot x/3)}{12(1+t/27)} .
$$

Here each of twelve directions includes its two aliases. Conditioning on the aliases of $p,q$ gives the same answer. The first pair cannot be antipodal. Nothing from the second local addition or a later delivery enters this prediction.

Let $P_x=(I+x\cdot\sigma)/2$, $B_p=I+p\cdot\sigma/3$ and $\Pi$ the symmetric projector. In the [existing representation](../QUANTUM.md) the effect of $x$ is $P_x\otimes P_x/4$. The matrix
$$
 \rho_{pq}=\Pi(B_p\otimes B_q)\Pi/(3+t/9)
$$
is positive definite on the symmetric space, has trace one by the swap identity and gives exactly the twelve probabilities by contraction. The existing span proof makes it unique within this representation. It is also the mixture of the finer preparations with their actual conditional weights.

## Spectrum and the irrationality check

Put $c=(1+t)/2$. Use the bisector as the third axis, so $p,q$ have third component $\sqrt c$ and opposite first components of magnitude $\sqrt{1-c}$. In the symmetric basis the central vector has unnormalized eigenvalue $8/9$. The other two have a common diagonal part $1+c/9$, opposite diagonal offsets $2\sqrt c/3$ and off-diagonal entry $-(1-c)/9$. Thus the ratios to the central eigenvalue are

$$
 r_\pm=\frac{9+c\pm\sqrt{36c+(1-c)^2}}{8}.
$$

For $c>0$ these straddle one strictly. At $t=1$ the two ratios are $2,1/2$. For the other possible cases $t=\pm1/\sqrt5$ the product $r_+r_-=(9-t)/8$ is greater than one. The discriminant $36c+(1-c)^2=(73+70t+t^2)/4$ has field norm $109456/400$ in $\mathbb Q(\sqrt5)$. This rational number is not a square since $330^2<109456<331^2$. A square in the field would have square norm. Conjugation of the resulting quadratic extension over this field therefore interchanges the two ratios, keeping $t$ fixed.

If the two positive gaps $\log r_+$ and $-\log r_-$ were commensurate there would be positive integers $m,n$ with $r_+^m r_-^n=1$. Apply that conjugation and divide to obtain $(r_+/r_-)^{m-n}=1$. Then $m=n$, contradicting the product bound. No numerical estimate of an irrational number enters the proof.

## Controlling an entire family of alternatives

Hold the eigenvectors fixed, order the probabilities from high to low, and give them weights proportional to $(1,z,z^2)$ for $0\le z\le1$. This covers equal logarithmic gaps, including the two limits. Put $D(z)=1+z+z^2$. On detector outcome $x$ write the alternative probability as $f_x(z)=(a_x+b_xz+c_xz^2)/D(z)$. Here $b_x=(1-(x\cdot\hat n)^2)/8$ for bisector $\hat n$. The sum $a_x+b_x+c_x=1/4$ and the known unequal-gap probability determine the other two coefficients.

The [profile check](spectrum.py) takes an arbitrary positive trial $z_0$ suggested by numerical minimization. With counts $n_x$ and log likelihood $\ell$, the inequality $\log u\le u-1$ gives

$$
 \ell(z)-\ell(z_0)\le
 \frac{\sum_x n_x[(a_x+b_xz+c_xz^2)/f_x(z_0)-D(z)]}{D(z)} .
$$

The numerator is quadratic. To prove a lower bound $L$ on the log advantage of the fixed law, subtract that numerator from $(\ell_{\rm law}-\ell(z_0)-L)D$. Check strict positivity at the endpoints and at any internal minimum with ball arithmetic. If this test fails, bisect the interval and repeat on both halves with their respective midpoints as new anchors and the same $L$. This proves an upper bound valid over the entire interval independent of optimizer success. The value at $z_0$ supplies the opposite bound. If the likelihood of the fixed law is at least 1,000 times the best alternative, it is at least that large against the true member under any member of this family. The probability of that event under that member is at most 0.001 by the likelihood-ratio bound. The four comparisons are reported individually.

## 2b · Shared events

The two gaps belong to a record-conditioned operator. With a *common* elapsed-time distribution and exactly vanishing mean cosine deficits at both gaps, [the clock theorem](../../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean#L63) would fix that duration. The ratio premise holds on the two unequal orbits. A later receipt of the same words at another home establishes neither deficit. Moreover $\rho_{pq}$ itself commutes with its modular generator. Advancing that reference alone would change no probability. A phase-sensitive preparation outside equilibrium, an implemented evolution on it and a comparison across shared appointments remain essential. No global clock, independent proper time, geometry or mass follows.
