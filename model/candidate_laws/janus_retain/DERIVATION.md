# How much of the next answer can a home keep?

Janus Retain is an experimental law. The final law remains open.
[Experiment and readings](README.md) · [Plan](PLAN.md) · [Exact checks](test_retain.py)

## 2a · A finite constraint on memory

Prepare a signed native port $p$ at one home. A colleague asks a weak question on another axis, then chooses a fresh sharp question independently. Score the last sign whenever that last axis coincides with the prepared axis in either orientation. Average over all twelve preparations. The correcting device cannot choose which late question to answer.

Work in the three coordinates of the [six sharp contrasts](../janus_balance/DERIVATION.md), with $U$ the six by three matrix of native axes and $U^\top U=2I$. The coordinates label response tables. They require no spatial interpretation. Put $g=1/\sqrt5$ and $t=2/\sqrt5$. For a fixed early answer let $n$ be the signed weak axis. Its mass is $A(p)=a(1+g n\cdot p)$ with $a=1/2$ for the decision alone and $a=1/4$ if we specify both pulses. Assume two properties.

1. Preparations with identical sharp frequencies have identical **joint** frequencies of this early answer and each late answer. This includes hidden mixtures. Hence each joint frequency is affine in $p$ on the native hull. Indeed the kernel of the map from weights to total weight and mean direction consists of scaled differences of such mixtures.
2. On each early branch the six conditional late contrasts $y$ obey $UU^\top y=2y$ and $\sum_i y_i^2\le2$. Thus $y=Ur$ with $|r|\le1$. This can be checked on the twelve preparations. The [repeated changes of detector](../janus_balance/DERIVATION.md) suffice for this bound if they extend to the conditional questions. Here the bound is a requirement on the apparatus.

The first property concerns joint weights, so it makes the **unnormalized** response $J(p)=A(p)r(p)=h+Vp$ affine. The second gives $|J(p)|\le A(p)$. Neither asserts a rule for updating the response. The contribution of this branch to the mean signed score $2P_{\rm correct}-1$ is $\operatorname{tr}V/3$, since the native preparations average to zero with second moment $I/3$.

### The two poles and the opposite ring fix the optimum

At $p=\pm n$, subtract the projections onto $n$. Then $n^\top Vn\le a$. Equality forces $J(\pm n)=\pm a(1\pm g)n$. The five preparations on the opposite ring are

$$
p_k=-g n+t m_k,\qquad
\sum_k m_k=0,\qquad
\sum_k m_k m_k^\top=\tfrac52(I-nn^\top).
$$

The $m_k$ are unit vectors perpendicular to $n$. These [identities](test_retain.py) follow by grouping the native second moment into poles and opposite rings. On this ring $A=a t^2$, hence

$$
\tfrac{5t}{2}(\operatorname{tr}V-n^\top Vn)
=\sum_k m_k\cdot J(p_k)\le5a t^2.
$$

Equality requires $J(p_k)=a t^2m_k$ for all five. Both bounds are attained together. The poles fix $h=ag n$ and $Vn=a n$, then the ring fixes $Vm_k=at m_k$. The unique optimal conditional response on the input hull is therefore

$$
r'=\frac{t r+[(1-t)n\cdot r+g]n}{1+g n\cdot r}.
$$

The denominator squared less the numerator's squared norm equals $t^2(1-|r|^2)$. In particular the formula extends to the ball and takes unit responses to unit responses. We use this extension for subsequent questions. The native optimization fixes the affine joint map, while its use on new preparations requires the same affine description there. Summing the trace bound gives $P_{\rm correct}\le(2+t)/3$. This fixes the statistics at equality. Many private implementations can agree on them.

In a basis along $n$ the two diagonal weights of a qubit density matrix acquire factors $a(1\pm g)$ and the off-diagonal entries acquire $at$. These are exactly the factors from multiplication on both sides by the positive square root of the effect. This identification checks consistency of whole sequences by composing the maps, including both pulse labels. The [theorem for certain states](../../../extra/machine_checked_finite_event_algebras.tex#L488-L516) concerns a projection. Neither weak answer has a certain input. We supplied a different criterion, best retention subject to the two properties above. A1 through A3 have yet to select it.

### Why checking the aligned detector alone fails

Consider $r'=(p+gn)/(1+gn\cdot p)$. Every native detector gives a legal probability on every native input. At a pole this is immediate. Away from the poles the aligned detector is always right, the weak axis gives a contrast of magnitude at most $2g/(1+g^2)$, and the remaining numerators have magnitude at most $g+g^2<1-g^2$. The joint weights are affine. Yet on the opposite ring $|r'|^2=5/4$. The sum of squared contrasts is $5/2$. This device can claim perfect recall only by dropping the second property. The [code](test_retain.py) checks all these directions. In the actual one-question trial the 66 aligned errors also exclude that device.

### What changes in the hardware

After one weak answer the vector $r'$ can already be a unit direction outside the twelve. For $p\cdot n=g$ its projection along $n$ is $2g/(1+g^2)$, strictly between $g$ and one. No mixture of native directions can produce that unit vector. Even a private table of six arbitrary signs $s$ in the unchanged Balance switch represents $U^\top s/(1+\sqrt5)$. [Enumerating all 64 tables](certificate.json) shows that the only unit responses are the twelve native ones. This excludes mixtures of those tables with the same linear switch. It leaves other encodings open.

The [law](law.py) retains the six contrasts, computable from the last sharp page and subsequent answers. For the last signed tag $e$ and desired unit direction $r'$ it turns the next question by a half turn about $e+r'$. This exchanges $e$ and $r'$. It uses the identity for coincident directions and a perpendicular axis when they are opposite. Inner products of six contrasts are half their ordinary dot product. The switch therefore reads the correct projection on the next axis, independent of which turn realizes it. The turn and the unused switch outlets stay private. All cuts use exact rational pairs in $\mathbb Q(\sqrt5)$.

## 2a · The best announced correction

Require the home to announce success before learning which sharp question comes last. Every aligned question must be answered perfectly on success. Allow further attempts and arbitrary intermediate labels. Keep both response properties for the joint event consisting of an initial answer and eventual success. Grouping successful labels preserves the norm bound by the triangle inequality.

Write its mass as $C(p)=c+b\cdot p$ and its unnormalized late response as $k+Wp$. On every native preparation $p$, perfection and the norm bound force $k+Wp=C(p)p$. The equality includes zero mass. Adding the two equations for opposite preparations gives $k=(b\cdot p)p$. Since the axes span and are nonparallel this requires $k=b=0$. Consequently success on this branch is equally likely on all inputs and $W=cI$. It cannot exceed the probability of the first answer on the least favorable input $-n$, so $c\le a(1-g)$. Adding branches bounds total recovery by $1-g$. Extra attempts cannot improve it. In particular a sharp signed reset after the weak answer loses the possibility of perfect recovery from the reset tag and early answer alone. Both opposite preparations could have produced that tag.

For the optimal memory above, write $z=n\cdot r$ and $z'=(z+g)/(1+gz)$. A second weak comparison on that axis returning the opposite answer has conditional probability $(1-g z')/2$. Substitution restores $r$ exactly on this branch. Either ordered reversal has joint probability $(1-g^2)/4=1/5$. To attain the maximum, increase the conditional probability of this reversal to

$$
\frac{1-g z'}{1+g}.
$$

That is a legal single outlet with maximum one. Keep its update. The complementary outlet has probability $g(1+z')/(1+g)$ and resets to $n$. In the [switch](law.py) the two loads are $1/(1+g)$ and $g/(1+g)$ with opposite currents. Joint masses on this first decision are $(1-g)/2$ for recovery and $g(1+z)/2$ for failure. The failed trials thus give an ordinary sharp comparison with the weak axis chosen uniformly, followed by its reset. Its mean aligned accuracy is $2/3$, giving overall $1-g/3$. This protocol maximizes the chance of **perfect announced recovery**. It sacrifices average accuracy compared with simply leaving the first response in place.

With an ordinary second weak question instead, grouping its answers and the first answers leaves the axial contrast intact and scales the perpendicular part by $t^2$. The overall aligned score is $(2+t^2)/3=14/15$. The same-sign fraction is $3/5$, so its conditional score is $8/9$. Either reversal restores every contrast, giving mean signed oblique contrast $g$. Here the orientation sign is taken relative to the preparation. For comparison, a signed reset immediately after the first weak answer gives mean aligned accuracy $(1+g/3)/2$ by the native second moment.

## 1 · What is assumed

The [six-axis constraint](../janus_balance/DERIVATION.md) motivates the preparation equivalence and norm bound. The fixed weak strength, privacy, the choice of which questions to ask and the demand to maximize the late score are supplied. The precomputed private table can depend on the retained response. The proof constrains the delivered questions and answers on a specified interface. Anyone reading the opening label or the practitioner's private table has more information. A classical computation from the earlier pages suffices to realize the law. This calculation establishes neither a quantum code on a composite system nor a particle that survived a repair.
