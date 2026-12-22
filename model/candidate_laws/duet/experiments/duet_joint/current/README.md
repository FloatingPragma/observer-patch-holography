# Can directed counts weigh the release?

These current predictions are conditional on the supplied [Joint instrument](../README.md) and its Born sampling of arriving slots.

**The twenty homes predicted all seven payments without timing a single return.** The angular curvature gave a smaller amount. On the sphere funded entirely by the ten repairs the recipient could spend 20 halves. The directed counts gave 19.906 to 20.084. Using angular curvature instead gave 19.676 to 19.860.

This is a test of [Duet Joint](../README.md) at level 0. The final law remains open. The contact turns, source and detector are supplied. Work here means additional accepted offers after credit. The rule couples the payment to a field difference by design. A current on a prescribed ring supplies no physical momentum on its own.

[Plan](PLAN.md) · [Run](run.py) · [Directed counts](currents.gz) · [Reader](read.py) · [Checks](test_current.py) · [Independent test with two rest detectors](REST.md)

## 1 · Substrate

In one preparation collect all the [spare halves from the repairs](../release/README.md). In six others supply the funds separately. All seven have one incident unit of squared writing per home. During each flight all homes have the same ready probability $p$. Keep it and the payment $w$ hidden. The known range $0.75<p<0.98$ and $0\le w\le32$ suffices for the stopping bound below.

Split one signal uniformly from home 5. At each home put the even and odd idle slots in the ratio $1:\mathrm{i}\sigma$ with $\sigma=\pm1$ and equal magnitudes. Use the same rotations regardless of the funding. Each home scores its arriving slot as $+1$ on the positive turn, $-1$ on the reverse turn and zero otherwise. The score uses the incoming slot label. The denominator includes every outcome.

## 2a · Observer measurements and effective fields

### What survives when the detector forgets the stop?

Reorder each home's contact slots by turn, positive, negative and unturned. On uniform amplitudes with this ordering, the exchange $S$ sends the first two slots to each other with phases $e^{\pm\mathrm{i}t}$. The third stays fixed. The even slot stays fixed and the odd slot changes sign. Write the direction of reflection as $v=(l,l,l,r,b)$ with positive contact and even entries. For now leave its weights unknown. Set

$$
s=\sin^2(t/2),\quad A=b^2,\quad B=2l^2,\quad
d=A+B s,\quad q=\sqrt d,\quad c=\sqrt{1-d}.
$$

Let $e=(I+S)v/(2c)$ and $o=(I-S)v/(2q)$. These are unit vectors and $v=ce+qo$. In this plane $S(2vv^*-I)$ sends the coordinates to $(a\cos\omega+b'\sin\omega,-a\sin\omega+b'\cos\omega)$ for input $(a,b')$, with $\omega=2\arcsin q$. The perpendicular parts of the even and odd launches acquire factors $(-1)^n$ and $1$. Thus the contact amplitudes at stop $n$ are the contact entries of $e,o$ with coefficients

$$
\frac1{\sqrt2}\left[
\frac r c(\cos n\omega-(-1)^n)+\mathrm{i}\sigma\frac b q\sin n\omega,\quad
-\frac r c\sin n\omega+\mathrm{i}\sigma\frac b q(\cos n\omega-1)
\right].
$$

For the score $W=\mathrm{diag}(1,-1,0,0,0)$ both diagonal elements in this plane vanish and $\langle e,Wo\rangle=-\mathrm{i}l^2\sin(t)/(cq)$. Multiplication gives the exact mean

$$
J_{\sigma,n}=\sigma K(t)(1+(-1)^n)(1-\cos n\omega),
\qquad K(t)=\frac{rb l^2\sin t}{d(1-d)}.
$$

This predicts zero current at every odd stop. It also predicts zero at every stop for the unpaid control. The [checks](test_current.py) compare both launch signs with the full exchange.

The detector averages over sixteen independent uniform choices from 0 to 95 added together. The parity mean vanishes. At frequency $z$ the absolute characteristic function is at most $(96|\sin(z/2)|)^{-16}$ by the geometric sum. For Joint, $A=(pw/128)^2$ and $B=p^2/3$, so $d<1/2$ and $q\ge0.75\sin(0.075)/\sqrt3$. This bounds the residuals at $\omega$ and $\pi+\omega$. Since $|K|\le1$ by $r\le c$, $b\le q$ and $\|W\|=1$, the mean differs from $\sigma K$ by less than $3\times10^{-8}$. The reader allows $10^{-6}$.

### Three turns fix both roots

Take half the difference of the two launch means. When the current is resolved, the ratio $\sin t/K(t)$ is a quadratic in $s$. Its unknown overall multiplier drops out of its two zeros

$$
-x=-A/B,\qquad y=(1-A)/B.
$$

Thus three distinct turns recover $A=x/(x+y)$ and $B=1/(x+y)$ without using the prices or fitting a beat. Interpolate the quadratic at a fourth turn to predict its current. This uses the uniform reflection description. A zero current or a change in detector efficiency with turn requires a separate test.

For Joint this gives the ready rate $p=\sqrt{3/(x+y)}$ and the work $w=128\sqrt{x/3}$. To test a different reading, take $k=2\sin(t/2)/\sqrt3$ and express the beat in local units. The same two roots give

$$
\frac{4\sin^2(\omega/2)}{p^2}=(w/64)^2+k^2,\qquad
\left[\left.\frac{d^2(\omega/p)}{dk^2}\right|_{k=0}\right]^{-1}
=\frac{\sin\omega(0)}p.
$$

For positive payment the angular curvature therefore gives $w_{\rm angle}=w\sqrt{y/(x+y)}$ in halves. In fact

$$
w_{\rm angle}<w<64\omega(0)/p.
$$

The first inequality follows from $A>0$ and the second from $\arcsin\sqrt A>\sqrt A$. This failure applies to using the same calibration for the beat and its curvature in this rule. The curvature is inferred from the current law. No detector observed an acceleration, and no elapsed proper time follows.

## 2b · Shared readings

Each of the twenty homes publishes its five counts for each launch and turn. Use the first three turns only. For $N=2^{27}$ copies per setting bound each signed mean by $\sqrt{2\log(112/0.004)/N}$ and each contrast by $\sqrt{\log(56/0.004)/N}$. A contrast averages $2N$ independent scores after reversing the second sign. Add the stopping allowance. For the 4096 independent stationary questions at 5 use $\sqrt{\log(14/0.002)/(2\cdot4096)}$. Hoeffding's inequality and the union bound give simultaneous coverage of at least 99% over 56 signed means, 28 contrasts and seven stationary fractions.

The three intervals for $\sin t/K(t)$ form a box. Interpolation is linear in those three numbers. At each of the eight corners the leading coefficient is negative, the constant is positive and the value at the withheld turn is positive. These properties hold throughout the box. On either side of zero the roots lie between the extreme corner roots. Indeed all corner polynomials have the same sign outside those bounds, as does any convex combination. The fourth value is bounded by the same corner method. Both $w$ and $w_{\rm angle}$ increase with $x$, and the latter increases with $y$ as well.

| Test | Result |
| --- | --- |
| Opposite signs of the launch | 28 of 28 consistent with reversal |
| Fourth turn, both signs | 14 of 14 within bounds |
| Home 5 ready fraction | 7 of 7 within bounds |
| Extra withdrawals, in shuffled order | 32, 20, 7, 20, 32, 7, 20 |
| Angular interval excludes the withdrawal | All five payments of 20 or 32 |
| Angular interval includes the withdrawal | Both payments of 7 |

The fourth preparation used the repair surplus alone. Its forecast for the positive fourth current was 0.12772 to 0.12840. The readings were 0.12810 and −0.12807. The inferred ready interval was 0.9488 to 0.9747. Home 5 answered ready 3941 times out of 4096. A separate collection gave twenty successful offers above the unpaid baseline. This agrees with the [independent return experiment](../release/README.md) under the same funding procedure. Neither receiver determines separate masses for the cancelling signs.

## Replay

The OPH Python extension ran from the [Collider checkout](https://github.com/muellerberndt/large-defect-collider/tree/b07fd7d1359da63afd2a4ce163e7583ede3d5e72). It executes all 1520 exchanges, mixes the full slot probabilities by the stopping distribution and samples the multinomial counts directly. The large sample describes detector copies on one preparation per setting. The law checks all twenty possible credits. Windows and Linux gave the same uncompressed SHA-256, 702521874bb753cf2312d39e0c1261e99579ce4f5f12098352903014d4d96cbc.

~~~sh
python -B -m model.candidate_laws.duet.experiments.duet_joint.current.run 3
python -B -m model.candidate_laws.duet.experiments.duet_joint.current.read
python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/duet/experiments/duet_joint/current
~~~
