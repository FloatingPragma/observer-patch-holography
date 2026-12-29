# Does the protected comparison preserve the Janus qubit?

**No, if the left input must remain the same qubit when the right input is fixed.** Two ways to prepare that input give exactly the same probability for every single Janus page. The protected comparison separates them. The obstruction already occurs at the first page, before any exchange.

[Janus Pair](README.md) · [Plan](PLAN.md) · [Run](mixture.py) · [Book receipts](mixture.json) · [Exact check](test_mixture.py)

## 2a · Two preparations

Let $q=0$, $a=1$, $b=10$ and $c=11$ denote four port directions, and write $g=1/\sqrt5$. Directions $a,b,c$ have dot product $g$ with $q$. Both $b$ and $c$ have dot product $-g$ with $a$. Keep the right input at $a$ and mix the left input $p$ independently at each home.

| Preparation | Input and probability | Mean input |
| --- | --- | --- |
| Axis | $q$ with $(1+g)/2$, $-q$ otherwise | $gq$ |
| Ring | $a$ with $g$, $b,c$ each with $(1-g)/2$ | $gq$ |

For the axis mixture use the decision of a private Janus comparison of $a$ to $q$. For the ring use the two pole pairs along $q$ and $a$ to select $a$. Their total weight is $g$. Split the remainder by hemisphere. The preparation and detector use separate draws. Observers do not see the selected input or the pole. Only the launch request is fixed. Later questions are uniform.

For any request $r$, the full [Janus](../janus/MEASUREMENTS.md) probability of input sign $x$ and decision $w$ is $(1+w\,p\cdot r)/4$, and the remaining sign is $xw$. The two mixtures consequently agree at every single-input setting. [Exact enumeration](test_mixture.py) also sums the two draws directly in units of $(1,\sqrt5)/1600$ at all twelve requests. After that page, a single-input reset depends only on the written report. No sequence of those questions recovers a difference.

## What the two readers see

At launch write $L,R$ for the two decisions and $Z=LR$. In the axis preparation $L$ is certain at each choice of $\pm q$ and $\mathbb E R=g$, hence $\mathbb E Z=g^2$. The ring gives $Z=1$ at $p=a$, and the common probe gives $\mathbb E Z=2g-1$ at $p=b,c$. Thus the predicted agreement probabilities are $3/5$ and $2g-1/5$. Their difference is $2g-4/5$, about 0.09443.

The [two groups of observers](reader.py) recover the same pages independently from their journals on 64 settled Level 1 screens per arm. Each first comparison counts once. Seeds start at 14186000 and 14186100. The [tables](mixture.json) give left input sign, right input sign, request sign and count. The inputs and the noise at launch are independent across homes under the declared sampling law. The later books need no independence assumption.

| First reading | Axis / 5,120 | Ring / 5,120 | Ring minus axis |
| --- | ---: | ---: | ---: |
| Positive left decision | 3,672 | 3,679 | 0.00137 |
| Positive right decision | 3,707 | 3,752 | 0.00879 |
| Agreement | 3,041 | 3,621 | 0.11328 |

Each difference individually has a conservative 95% Hoeffding half-width of 0.02685. Exact equality of the marginal laws follows from the pole sums. The counts alone could only bound a difference.

## The cost of preserving the equivalence

Keep only the two Janus decision marginals and demand that equivalent mixtures remain indistinguishable to the joint detector with a fixed right input. No choice of hidden poles or independent simulation is required for this bound.

At $p=b,c$ both decisions have mean $g$. Their disagreement probability is at most the sum of their negative probabilities, so $\mathbb E Z\ge 2g-1$. Write $z_a$ for the mean at $p=a$. The axis mean $g^2$ follows from the marginals alone. If the two preparations still agree, then

$$
g^2\ge g z_a+(1-g)(2g-1),
\qquad z_a\le 8g-3,
\qquad \Pr(L\ne R\mid a,a,q)\ge 2-4g.
$$

This costs at least **21.11% disagreement** even with equal inputs. Conversely, perfect agreement costs at least $2g-4/5$ in the observable probability difference between the two preparations. The common probe attains the latter bound.

**Sharpness on this finite menu.** For arbitrary port inputs $p,a$ and request $q$, put $u=p\cdot q$, $v=a\cdot q$, $\lambda=2\sqrt5-4$ and $z=\lambda p\cdot a+(1-\lambda)uv$. Assign probability $(1+l u+r v+lr z)/4$ to decisions $l,r\in\{-1,1\}$. This expression is separately affine in the two input vectors. It has the required marginals. [Integer comparisons](test_mixture.py) certify all 6,912 probabilities are nonnegative and equal oblique inputs attain $z=8g-3$. Independent fair input signs and the corresponding request signs complete the two single-page marginals. This constructs a finite probability table. It changes the joint detector and makes no claim to a quantum implementation or to repair dynamics.

**If the left input really is a qubit.** Fix the right preparation. The left marginal is a sharp rank-one measurement because its probabilities on the twelve directions fix the effect by linearity. Any joint effect for $L=l,R=r$ lies between zero and that rank-one projector, hence is a multiple of it. The right probability is constant on the left inputs $q$ and $-q$, so these multiples for $l=+1$ and $-1$ are equal for each $r$. The decisions factor. Equal oblique inputs would disagree with probability $(1-g^2)/2=2/5$. The finite bound and the qubit requirement answer different questions.

These exclusions apply to this fresh interface with a fixed independent right preparation. One could enlarge the operational description of the input, or restrict which comparisons coexist. Either choice needs its own predictions. Treating the protected sign as a quantum particle would skip this test.
