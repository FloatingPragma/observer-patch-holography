# Can an unresolved mixture imitate the two phases?

**Janus Scatter · echo experiment · 2b.** Yes. On 80 homes take zero transfers with probability $g^8/(1+g^8)$ and eight otherwise, with $g=3/5$. The two [phase](PHASE_PLAN.md) responses point in the directions for four transfers. Both have a smaller positive gain because $\cos(4\theta)=17/81$ in both modes. The count is never four. This is a calculation on the free echo law. The final law remains open.

## A separate test with attenuation restored

Use the same sham inputs and B panels as the phase test. This follow-up was chosen after the spectral calculation, before scoring these panels. Test one common count per release, independent of all draws. Assume the distribution at each appointment stays fixed across independent releases. Conditioned on the count, the whole transfer matrix and the final detector follow the free echo law. Count zero means a fresh B measurement on the opening directions.

For the normalized Frobenius inner product form the Gram matrix of $I,U,\ldots,U^L$, with $L=8$ on 20 homes and 12 on 80. Use the inverse Gram row for $t$ as coefficients for a matrix $H_t$ dual to transfer $t$, from zero to four. Check invertibility exactly. The scalar reading $Y=b^\top H_t x/m$ at appointment $t$ has conditional mean $T=dg^t$ for the right count and zero for other counts through $L$. For any larger count bound its mean above by $E=dg^{L+1}\sqrt{(G^{-1})_{tt}}$ using Cauchy. Conditional variance is bounded by $v=1.8(G^{-1})_{tt}/m$.

For $q=0,.001,\ldots,.999$ in that order, test that the probability of the right count is at most $q$. Put $Q=qT+(1-q)E$, $V=v+q(1-q)(T-E)^2$, $a=\sqrt{2\log(1000)/(NV)}$ for $N$ releases. Multiply the factors
$$
 \frac{1+z+z^2/2}{1+a^2 V/2},\qquad z=\max(-1,a(Y-Q)).
$$
Stop at the first product at or below 1,000. Report the last rejected value, or zero when none was rejected. To overstate the true probability requires rejecting the first true null. Use the union bound across ten appointments. Report the weakest remaining ambiguity and the effect on the explicit zero-or-eight alternative. This is a test of wave transfer counts under a specified service. Arbitrary waiting between transfers remains invisible.
