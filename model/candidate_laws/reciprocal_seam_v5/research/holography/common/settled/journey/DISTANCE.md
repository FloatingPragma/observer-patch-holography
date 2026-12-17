# Recovering contact distances and a local entropy weight

[Named observers, preparation and replay](README.md) · [Blank line](clock.py) · [Charged line](electric.py) · [Calibrated distances](distance.py) · [Checks](test_readings.py)

## 2a · Which record has the ball weight?

On the [twelve-home line](../returns/README.md#receivers-and-preparation) supply vacancies outside C,A,B,D and blank fields. Count the first terminal side choice within AC or BD as a departure from its birth contact $k=5$ or $7$. Each subsequent sharp position chooses the next active contact one step left or right. The recorded appointment order gives this fact directly. Keep the same trial for all cuts. For $a<k<b$, let $u=k-a$, $v=b-k$. For a birth outside the open interval set both counts to zero.

Up to first exit, the expected number of departures is $uv$ by the first-step recurrence. At each departure from $k$ the chance of no return averages $1/u$ and $1/v$. The mean count at $k$ is therefore $g=2uv/(u+v)$, twice the flat conformal ball weight in contact units. The full stopped path has entropy $uv\ln2$. Retaining just the directions at birth and their stop gives $g[\ln2+(h(1/u)+h(1/v))/2]$ by the entropy chain rule, with $h$ binary entropy in nats. The stopping decision carries information.

A third record uses a fixed number $K$ of ordinary departures. Set aside all departures at $k$ before exit. After exit continue the monitored release, treating all further departures as ordinary. Retain the primary arm and **both** strings up to the $K$th ordinary letter. The past tells which string supplies the next letter. Each set-aside letter is followed by an ordinary one. With $M\le K$ letters set aside, exactly $2^{K-M}$ unused suffixes complete a bank of $2K$ letters. The two strings together have entropy $(K+\mathbb E M)\ln2$ conditional on the arm. Only the blank line gives the independent fair ordinary string used for the subtraction here. At side weight $x$ the full entropy is
$$
 h(x)+[K+(1-x)\mathbb E_5M+x\mathbb E_7M]\ln2 .
$$
At $x=1/2$ the suffix capacity cancels its derivative. On cut 4–10 the three limiting slopes are 2.772589, 2.416737 and .924196 nats. All three vanish on 3–9. [All 55 cuts](clock.json) include 220 exhaustive word checks at caps 2 and 4. The worst mean truncation at 1024 is below $9.18\,10^{-26}$. Independent samples use 65,536 trials per listed setting. Relative to the [rightward-only convention](../returns/README.md#the-finite-radius-constraint) counting both directions doubles the required $d/\tau$ to $4\ln2/\pi^2$ under the same midpoint and pulse assumptions. The choice of physical region and proper calibration remains open.

## 2a · Effect of the recorded electric field

On the archived eight-home preparation the two passive endpoints terminate an exit trial before their gate. The 280 charge and position words with nine appointment slots suffice. The exchange probability is $[(\pi/4)\sin\omega/\omega]^2$ with $\omega^2=(\pi/4)^2+[(F'^2-F^2)/216]^2$. [The Bellman calculation](electric.json) bounds each rate with 200-bit arithmetic. Integer residuals for the expected number of steps give a positive supersolution below 400 on the transient words, bounding the error of the mean birth counts by $2\,10^{-9}$. For cut 2–10 these counts are 3.750262718520 and 3.750776337296. Resetting only the rightmost field from +4 to zero gives 3.750059496655 for each.

The tabulated contrast times $\ln2$ is .0003560134 nats. For the **joint** stopped prefix at $K=256$, the entropy slope is strictly above .000308. To see this, the right-minus-left bias has magnitude below .00061 and the entropy deficit per active letter given its past is at most $1.824\,10^{-7}$ nats. Mixing over unreported charge histories preserves this upper bound by concavity. For the killed walk of width $n\le8$, the positive function $\sin(\pi j/n)$ at interior distance $j$ has expected next value at most $(\cos(\pi/8)+.00061)$ times its current value. Its minimum is above .38 and the factor is below .925. The omitted mean is below $.925^{256}/(.38\cdot .075)<10^{-7}$. The mean prefix length is below 261 on either arm. Both deficits are nonnegative, so the error in their difference is bounded by the larger one. Subtract $261(1.824\,10^{-7})+10^{-7}$ and the count error. This argument does not condition on future ordinary letters. The [separate causal ledger](../ledger/README.md) scores a different entropy.

## 2b · Recovering both distances

Let $g$ count expected birth departures including the first and $r$ the chance of a right exit. Sum the predicted right-minus-left departure probabilities from incoming field and charge readings below, at and above $k$, then take expectations $L,M,R$. The initial fair departure contributes zero drift. Telescoping the two positive parts $(k-j)_+$ and $(j-k)_+$ gives
$$
 (1-r)u=-L+(g-M)/2,\qquad rv=R+(g+M)/2 .
$$
For $0<r<1$ these recover both lengths. [Lean](Journey.lean) also checks
$$
 \frac{uv}{u+v}=\frac g2-\frac{vL+(v-u)M/2-uR}{u+v}.
$$
[Thirty tests per field](distance.json) recover the target lengths to $2\,10^{-11}$ in floating point. Ignoring the drift gives maximum errors .001194, .0000676 and .0158683 for fields +4, 0 and +16. The latter two are prepared controls. At fixed $k$, the reciprocal diagonal Green response of a scalar tridiagonal chain with fixed coefficients splits into left and right terms by eliminating each side. Its mixed four-cut difference vanishes. For $1/g$ at +4 the differences are $-2.08732\,10^{-6}$ for $k=5$, ends $(2,4)\times(7,10)$ and $-1.49912\,10^{-5}$ for $k=7$, ends $(2,6)\times(9,10)$. A common rescaling cannot remove them.

The recovered lengths count contacts. [Paired clocks](../chronometry/README.md) and [transverse returns](../parallax/README.md) show which extra measurements would be needed to identify proper lengths or a de Sitter radius.
