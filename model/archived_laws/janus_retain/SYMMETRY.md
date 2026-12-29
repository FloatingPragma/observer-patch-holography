# Can recovery select the rule without prescribing a qubit update?

Janus Retain is experimental. The final law remains open.
[Results](README.md) · [Plan](PLAN.md) · [Score bound](DERIVATION.md)

## 2a · Replace the optimum with four comparisons

Take the [six contrasts](../janus_balance/DERIVATION.md) at a home. Assume the three linear checks $UU^\top y=2y$ on their means. Write $y=Ur$. Assume the twelve native sharp calibrations $r=p$. Allow the experimenter to mix preparations secretly. Equal sharp means must give equal complete frequencies on the fresh interface, including after any earlier preparation of the same readings. The same question must work again on its own outputs. These are assumptions. We can now drop the bound on squared contrasts and the requirement to maximize accuracy.

The frequency of any fixed sequence is affine in $r$. On the native hull use equivalence of mixtures as in the [score proof](DERIVATION.md). For any further reachable $r$, mix it in sufficiently small proportion with the balanced preparation of mean zero. The result lies inside the native hull since zero is interior. Comparing the two ways to prepare this mixture fixes the same affine extension at $r$. The argument needs mixture equivalence even between preparations with different pasts. In particular it excludes a device that consults a hidden copy of the input after the current response has been specified.

Use a question with two possible decisions. Assume relabelling covariance under proper port turns and under reversing the question while interchanging the signs. The first pulse is fair conditional on the decision. Let $n$ denote the signed axis of the decision, $z=n\cdot r$ and $v=r-zn$. Write $A_n$ for the probability of this decision and $J_n=A_n r'$ for the unnormalized subsequent response. Both are affine by applying the preceding argument to the decision and to its joint frequencies with every late sharp question. The fivefold stabilizer of $n$ gives $2A_n=1+\lambda z$. It forbids a fixed transverse vector or any linear mixing between axial and transverse coordinates. On the transverse plane a real map commuting with a fifth turn has form $xI+yK_n$ with $K_n v=n\times v$. The scalars agree for all signed axes. Impose four requirements.

1. **Keep the poles.** Either decision on either pole leaves its sharp preparation unchanged. Require both decisions possible there. Substituting $r=\pm n$ fixes the constant and axial parts of $2J_n$ to $(z+\lambda)n$.
2. **Balance the opposite ring.** For a preparation on the ring $z=-1/\sqrt5$, a subsequent sharp comparison with $n$ has zero mean after this decision. Thus $\lambda=g=1/\sqrt5$. Put $t=\sqrt{1-g^2}$.
3. **Undo the answer.** Two opposite decisions on this axis restore the original contrasts. The second normalization factor is $1-g(z+g)/(1+gz)=t^2/(1+gz)$. The two transverse factors multiply to $(xI-yK_n)(xI+yK_n)=(x^2+y^2)I$ on the plane. Hence $x^2+y^2=t^2$. The axial contrast already returns and either ordered pair has probability $t^2/4$.
4. **Preserve the bearing of a detector setting.** On the opposite ring compare the two neighbours of the initial port in that ring. Require equal conditional contrasts and positive contrast on the initial port itself. Their difference is $2y\sin(2\pi/5)$ with orientation chosen by the ring order. The initial contrast is $x$. Therefore $y=0$ and $x=t$.

Together these select

$$
r'=\frac{(z+g)n+t v}{1+g z}.
$$

This is exactly the update implemented by [the private switch](law.py). The derivation uses no continuous detector menu. The norm bound follows for native preparations, mixtures and their descendants from the squared-norm identity in the [first derivation](DERIVATION.md). Neither argument requires inserting a matrix of quantum amplitudes into a repair. The relabellings, measurement interface and operational constraints still need physical justification. In particular the fourth comparison selects a registration between successive detectors.

## 2a · A reversible alternative

Without the last requirement a rotation by any fixed angle around the signed axis works. Opposite answers cancel this twist. All native zeros, poles and reversal counts in the first three requirements survive. A positive fifth turn even permutes the existing ports. The [control](test_twist.py) turns the late request backwards by one place in the native cycle and checks all choices of preparation, signed axis and late detector. The alternative is a calculation on the law.

## 2b · A withheld direction checks the choice

A new block of 512 complete 20 home screens follows the [frozen protocol](PLAN.md) for one weak question. For each of 3,413 opposite-ring decisions, home 0 supplies the preparation $p$ from its copies and the relevant service peers supply the decision and the later sharp sign. Write $m=(p+gn)/t$. Use the three directions $n,m,n\times m$ in order. With the late question $i$ drawn independently and uniformly and its sign $w_i$, the estimate along $d$ is $3w_i u_i\cdot d$. Its conditional mean is $r'\cdot d$ by the native second moment. Each estimate lies in $[-3,3]$.

| Prediction or reading | Axis | Initial transverse direction | Oriented tangent |
|---|---:|---:|---:|
| Unturned | 0 | 1 | 0 |
| One fifth turn | 0 | 0.3090 | 0.9511 |
| [Observed means](twist.json) | −0.0810 | 0.9890 | −0.0479 |

The simultaneous 95 percent Hoeffding radius under independent tickets is $6\sqrt{\log(120)/(2\cdot3413)}<0.159$. Both transverse readings exclude the fifth turn. Within the fixed-angle family the cosine must be positive, and the tangent interval restricts the angle to about $[-11.94,6.38]$ degrees modulo a full turn. Small twists remain possible at this resolution. The [reader](twist.py) stores the third mean multiplied by $\sin(2\pi/5)$ for exact arithmetic. The orientation is the order in the native cycle around $n$. None of these detector directions is a measured direction in physical space.
