# Can a question reach across two contacts?

**A near answer depends on a fresh far answer, by the amount predicted from the three-home reference.** The signed score was −.5208 on 20 homes and −.5215 on 80. The prediction was −.5236. When the middle home ignored the far answer, the scores were −.0026 and +.0020.

[Plan](PATH_PLAN.md) · [Service](path.py) · [Reader and audit](path_trial.py) · [Sign counts](path.json) · [Checks](test_path.py)

This is the experimental Janus Balance law. Janus is the reference candidate and the final law is unknown. OPH-04 and OPH-09 remain partial. The [pair calibration](RING.md) carries over. The new ingredient is a single middle input for two contacts. The experiment implements a transported question by successive local measurements. The choice to ask those questions is supplied.

## 1 · A restriction before searching

Suppose a proposed generator is a sum of mutually commuting terms on contacts. Every term away from the receiver commutes with its initial question. In the conjugation, the factors away from the receiver can all be moved next to the question and cancelled. Hence for **every** elapsed parameter the question still acts only on the receiver and its immediate neighbours. Changing a fresh product input two contacts away cannot affect its mean. Initial correlations, a nonlocal question or a separate communication protocol would not be covered.

In particular, extending the [single contact](CONTACT.md) by summing couplings of the same axial sign at every incident contact fails this test. Giving separate factors to the contacts at a home also fails if they never interact. This exclusion concerns the proposed modular mechanism. It does not exclude other means of sending a message.

## 1 · What the middle home keeps

Use paths with two contacts and no direct endpoint connection. The receiver, middle and sender are for example 1, 0, 2 on 20 homes and 4, 0, 3 on 80 homes. The middle first shares an opening orientation with the receiver and then a fresh one with the sender. Let $l,r$ be the respective products of the reported masks. Use endpoint inputs with the original private signs $u,v$ on 0. The central private signs are $i=lu$ and $j=rv$. The middle retains port 4 for equal signs and 5 for different ones, with sign $ai$. Here $a$ is the first acceptance sign at the middle. Neither joint opening asks for a future setting.

By the [opening calculation](CONTACT.md#1--change-one-orientation), given both public openings the two endpoint signs remain independent fair signs and $a$ has independent mean $g=1/\sqrt5$. The idle replies use their own tickets. All statements about this reference condition on the prefix before the axial read. A measurement already made of $u$ or $v$ would change that conditioning.

## 2a · Recover the generator

Write $u_p$ for the unit direction of port $p$ and set

$$
d=(u_4+u_5)/2,\qquad e=(u_4-u_5)/2,\qquad s=(1+g)/2.
$$

The conditional middle direction is $a(i d+j e)$, where $i,j$ are the two signs. Its mean at fixed $u,v$ is $g(lu d+rv e)$. Let $D=d\cdot\sigma$, $E=e\cdot\sigma$ and $Z=u_0\cdot\sigma$ denote spin questions. In receiver, middle, sender order the mixture of the four conditional product preparations gives

$$
\rho=\frac{I+gK}{8},\qquad
K=l\,Z\otimes D\otimes I+r\,I\otimes E\otimes Z.
$$

This is a representation of the product response table. The construction of the mixture supplies the full table. The direct quiet tests below sample two of the middle axes. Because $d\cdot e=0$, $D E+E D=0$. Also $D^2=sI$ and $E^2=(1-s)I$. Thus $K^2=I$, $\rho$ is faithful and

$$
\log\rho=\text{scalar}\ I +\tfrac12 L K,\qquad
L=\log((1+g)/(1-g)).
$$

Only adjacent terms occur. Their commutator is nonzero. Cancellation of the cross terms in the **square** is important. Taking the logarithm of a generic sum of adjacent terms need not preserve its range. Here the generator is calculated from the preparation. No propagation coefficient has been chosen from the path scores.

## 2a · Recover a local implementation of the changed question

Put $n=u_0$, $q=u_1$, $\alpha=2\pi/5$ and $\theta=2\alpha$. The elapsed parameter is two of the original intervals $\alpha/L$. Use $U=\cos(\theta/2)I-\mathrm i\sin(\theta/2)K$ after dropping the scalar phase. Consider the receiver question $Q=q\cdot\sigma$ conjugated by $U$. The first commutator with $K$ has no sender factor. The term $KQK$ does. In the sender block $Z=\lambda$, multiplication gives

$$
UQU^*=(c\cdot\sigma)\otimes I
+l((n\times q)\cdot\sigma)\otimes (b_{r\lambda}\cdot\sigma)
$$

with the sender identity suppressed and

$$
\begin{aligned}
c&=q+s(1-\cos\theta)(g n-q),\\
b_h&=\sin\theta\,d-h(1-\cos\theta)(d\times e).
\end{aligned}
$$

For example the mixed term in $KQK$ is $lr[Z,Q]\otimes DE\otimes Z$. The two factors of $\mathrm i$ in the commutator and in $DE$ give the minus sign. With the native ring $(1,7,10,11,5)$ about 0, direct substitution gives

$$
b_+ = \sin\alpha\,u_{11},\quad b_-=\sin\alpha\,u_9,\qquad
c\pm\sin\alpha(n\times q)=2g n-u_{5\ \mathrm{or}\ 7}
$$

where plus uses 5 and minus uses 7. These identities can be checked with $n=(0,0,1)$, the five ring vectors $(2g\cos(k\alpha),2g\sin(k\alpha),g)$ and their negatives. The common orientation convention is fixed by the native cyclic order.

So ask the sender on 0. Ask the middle on 11 or 9 according to the sign of $r\lambda$. For its answer $\beta$ the receiver asks on 5 or 7 according to $l\beta$, with the existing [half turn about 0](echo.py). The last two possibilities have unit length. Summing over the two earlier answers recovers the conjugated endpoint question. This is a measurement of one observable. The sequence reads and disturbs the other inputs.

The [independent matrix calculation](test_path.py) constructs $\rho$ by averaging the prepared signs, diagonalizes it and compares the resulting conjugation with the full detector operator at all four parities. It also checks all 1,728 native product triples per parity within $10^{-13}$. No matrix exponential or fitted angle enters the service. The actual decision probabilities use rational combinations of one and $\sqrt5$.

## 2b · Predictions from copies at the middle

The quiet read asks both ends on 0 and the middle on 4 or 5 using its first mask. Its three means and the endpoint product vanish. Multiplying the near and middle answers by $l$ gives mean $gs$ for either setting. Multiplying the middle and far answers by $r$ gives $g(1-s)$ on 4 and its negative on 5. The first mask alone leaves the acceptance law intact.

On fresh probes the sender, middle and receiver use their own preceding fair masks $\tau,\gamma,\sigma$ as signs on ports 1, 8 and 7 respectively. The middle reads its own reports and the direct copies from both ends. With $w$ the final receiver answer, the conditional means are

$$
\begin{aligned}
\mathbb E[\tau\lambda]&=g,\\
\mathbb E[\gamma\beta\mid r\lambda]&=s-1-sr\lambda,\\
\mathbb E[\sigma w\mid l\beta]&=g(1-g)/2+s l\beta.
\end{aligned}
$$

Consequently $T=\mathbb E[\sigma\gamma lr\lambda w]=-s^2$. Replacing $\lambda$ by $\tau$ gives $W=gT$. A protocol with the earlier masks but no access to the unpredictable part of the sender decision predicts $T-gW=0$ under independent fresh tickets. The cut setting asks on 11 at the middle regardless of $\lambda$. Its two predictions are zero.

| Homes | Paths per release | Comparisons per arm | Connected $T$ | Cut $T$ | Upper bound on connected $T-gW$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 6 | 768 | −.5208 | −.0026 | −.197 |
| 80 | 24 | 3,072 | −.5215 | .0020 | −.319 |

The two contacts agree on all copied pages and the first and last homes agree on all openings. The middle can score the complete comparison. The endpoints need additional reports to see each other's books. Every [prediction](PATH_PLAN.md) lies in its simultaneous 95 percent interval using radius $\sqrt{2\log(3040)/N}$ for 76 means. The assumptions are independent ideal tickets across paths and releases with only the stated orientation shared within a contact. No independence of different means on one path is required. The fresh radii are below .145 and .073. The cut intervals contain zero for $T-gW$.

This excludes the commuting generator explanation **for this endpoint response on fresh probes**. A classical relay following these same instructions gives exactly these results. There is no evidence here of propagation beyond the two contacts, free field evolution, proper flight time, spatial depth, gravity or mass. The interval calibrates the movement of questions across specified preparations. It does not time the service.

The [support bound](SUPPORT.md) shows that the two eigenvalues here already attain the longest possible path for a fixed generator of this form.

## Replay

The [receipt](path.json) contains the atlas hash, preparation, book digest and negative then positive counts in [plan order](PATH_PLAN.md). The [replay](path_trial.py) checks every delivery, the two public streams at each contact and the switches by integer comparisons. It recomputes the changed projections independently of the turn routine. The first seed of each block gives identical books under all three orders.

~~~sh
python -B -m model.candidate_laws.janus_balance.path_trial
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/test_path.py
~~~
