# Can three cosine averages test every sharp split?

**Yes, even for mixtures of arbitrary signed amounts.** This is an exact
inference for a listener retaining only cosine averages. It is a proposed
readout of the [charged route](../../row_02/catalogue_balance/LISTENERS.md).
The [six simulations](../../row_02/catalogue_balance/listeners.json)
give signed increments. They include no noisy cosine trials.

At footprint 79044661257994, observer 1553752691 compares its first
increment with 1553752689. Use the same incoming field, empty receiving
stations and no intervening free update. Write $x,y$ for the negatives
of the charges left at H and A respectively at formation. The two
contributions to this listener have opposite signs. With a common
nonzero gain $g$ the shift is $X=g(y-x)/9$. Withhold formation and send
the double instead to calibrate $T=gS/9$, where $S=x+y$ is the same
nonzero parent amount on every copy. Thus

$$ T^2-X^2=4g^2xy/81. $$

The upper and lower deliveries give opposite shifts of magnitude 1/3
at unit gain, equal to the double's magnitude. Equal halves give zero.
The implication concerns contacts where this routing and balance hold.
An unbooked delivery or a variable parent would require a different test.

## Remove a common noise distribution

Use separate copies for the transfer, double and blank. Each meter adds
an independent draw from the same distribution, independent of the
transfer. A fixed common offset is allowed. Let $Y=X+N$ and let $B,B'$
be independent blanks. At angular frequency $w$ compare

$$
r(w)=\frac{\mathbb E\cos(w(Y-B))}{\mathbb E\cos(w(B'-B))}
    =\mathbb E\cos(wX).
$$

Independence gives the same real factor $|\mathbb E e^{iwN}|^2$
in numerator and denominator. Using the double in place of the
transfer gives $c(w)=\cos(wT)$. Require nonzero denominators.
Frequencies sufficiently close to zero always meet that condition by
continuity. No moment of the noise or of $X$ is required.

## Why the three readings suffice

Choose positive $p<q$ with irrational ratio and require $|c(w)|<1$
for $w=p,q,q-p$. For instance at $T=1/3$ one may use $p=3\pi/2$ and
$q=\sqrt2 p$ if the blank permits. Use the same distribution of
transfers at all settings. Suppose $r(w)=c(w)$ at all three.

Take the real Gram matrix $G(z)$ of the three unit vectors at angles
$0,pz,qz$ in the plane. Its off-diagonal entries are the three cosines,
so $\mathbb E G(X)=G(T)$. A null vector $h$ of $G(T)$ is

$$ h=(\sin((q-p)T),-\sin(qT),\sin(pT)). $$

All three entries are nonzero. The nonnegative score
$h^\top G(X)h=|h_1+h_2 e^{ipX}+h_3 e^{iqX}|^2$ has mean zero.
It therefore vanishes on the support of the transfer distribution.
The three terms form a nondegenerate triangle with the first side fixed.
There are just two choices for its third vertex, related by reflection.
Hence $pX$ and $qX$ agree modulo $2\pi$ with $pT$ and $qT$ up to
**one common sign**. Irrationality excludes a nonzero common period.
Thus $X=\pm T$ on the support, so every split is $(0,S)$ or $(S,0)$.
Conversely either order passes with any mixing weights.

## Why two frequencies can fail

Count one scalar cosine mean per frequency on the unknown ensemble.
Allow any finite mixture and an unbounded real range. Even with the
blank and parent known exactly, commensurate probes miss a common
period. For incommensurate $p,q$, the pairs
$(\cos(pz),\cos(qz))$ are dense in the square. Indeed fixing $pz$
modulo $2\pi$ leaves steps of $2\pi q/p$ in the second angle. Integer
multiples of this step approach zero modulo a turn by pigeonholing,
and repeated small steps approximate every angle.

An interior target lies strictly inside a triangle of three other
attainable pairs. Its barycentric weights give a finite rival mixture.
On an edge fix the extreme coordinate and take two attainable values
bracketing the other. A corner would require both $pT$ and $qT$ to
be integer multiples of $\pi$, impossible for nonzero $T$ and an
irrational ratio. Every rival shift $z$ is realized by setting
$x=(S-9z/g)/2$ and $y=S-x$.

Three is minimal in this restricted class. The same density also
permits arbitrarily close aliases at finite precision, so the exact
claim requires exact averages. A raw signed meter, bounded prior or
other statistic changes the comparison. This tests the shifts after
the [electric assignment](../catalogue_echo/PRODUCER.md). It leaves
the independent selection of that assignment open.
