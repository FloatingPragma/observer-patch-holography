# A fourth date separates the tide from the clock

**2a and 2b · observer 7 · [PC-001069](https://openrsi.foundation/openrsi-physics/commons/p/PC-001069/) and the OW-27 calibration.** A clock fit can absorb part of a gravitational response. With one intermediate date the [three-direction test](RELATIVE.md) uses zero trace to remove the ambiguity. With **two** intermediate dates the observers can recover the trace as well, provided the tide has at least two different principal values. No reference clock outside the experiment is needed. The recovered quantities are two fractions of one proper interval and a tensor in units of that interval.

[The same books](relative.py) at 7 allow a fourth trigger. Begin at credit 260, payment 74 from 18, before the three receipts 261–263. On every one of the 36 settings the two proposed calendars now read

$$
 (0,10,11,12),\qquad (0,10,12-1/1536,12).
$$

These arise from the local dates and the proposed extra flight on the 16–7 edge. For a constant conversion and equal delays they predict $x=5/6$ and respectively $y=11/12$ or $1-1/18432$. These numbers identify a proposed test. The books do not contain the separation vectors. In particular the last two samples in the second proposal are very close together. The exact identification proof below does not guarantee adequate resolution there.

## Uniqueness on the measured axes

Keep the freely falling reference, parallel frame and three independent relative launches of the [relative motion calculation](RELATIVE.md). Require a common constant real symmetric matrix $A=T^2 E$ over this longer interval of duration $T$, with eigenvalues in $[-1,1]$. This time **allow any trace**. With the first and last samples called 0 and 1, let the unknown sampling fractions be $0<x<y<1$. Require a common trigger for all three launches at each reading. The columns of $Y$ are separation vectors. Read
$$
 Q_1=Y(x)Y(1)^{-1},\quad Q_2=Y(y)Y(1)^{-1}.
$$

In the linear separation limit these must be the two symmetric matrices $q(x,A),q(y,A)$ where
$$
 q(u,k)=\sin(u\sqrt{k})/\sin\sqrt{k}
$$
with the real hyperbolic continuation for $k<0$ and limit $u$ at zero. This follows by solving $Y''=-AY$ with $Y(0)=0$ in the principal frame. Both functions increase strictly with $u$ and with $k$ in the interior, as [proved here](RELATIVE.md#three-directions-recover-the-tide-and-the-time-fraction).

Diagonalize the first matrix. The second must be scalar on each of its eigenspaces and have the same ordering. Write $a_i,b_i$ for the respective measured ratios along an axis, with $0<a_i<b_i<1$. For each proposed $x$ solve
$$
 q(x,k_i)=a_i,\qquad q(y_i,k_i)=b_i.
$$
The common admissible $x$ range is an interval obtained by intersecting the ranges for $k_i\in[-1,1]$. Each $k_i(x)$ is unique and decreasing. Each $y_i(x)$ is unique with $x<y_i<1$. A fit requires all $y_i$ equal.

**Theorem.** If any two $a_i$ differ then there is at most one fit. To find it take $a_i>a_j$ and locate the zero of $y_i-y_j$ on the interval, checking the endpoints. Verify all other axes and the original matrices, and reserve a fourth launch as a prediction. On success the eigenspaces and $k_i$ fix $A$ without any choice within a repeated eigenspace.

For the proof set
$$
 R(k,u)=\frac{\partial_k q}{\partial_u q}
       =\frac{u-\cot\sqrt{k}\tan(u\sqrt{k})}{2k}.
$$
The apparent singularity at zero is removable, with limit $u(1-u^2)/6$. Implicit differentiation gives $y_i'=R(k_i,y_i)/R(k_i,x)$. We show below that this quotient for fixed $y>x$ is **strictly increasing in $k$**. Thus at every zero of $y_i-y_j$ its derivative is positive because $k_i>k_j$. Two upward crossings would require another zero without that sign. The functions extend smoothly past feasible endpoints, so the argument includes boundary solutions.

## Why the crossings have one sign

The argument in fact works on any compact interval of eigenvalues below $\pi^2/4$, before the first maximum in the oscillatory solution. On that domain the positive Green kernel argument still applies and $\partial_u q>0$. Define
$$
 F(z)=\frac{\tan\sqrt z}{\sqrt z},\qquad F(-r^2)=\tanh(r)/r,\qquad F(0)=1 .
$$
Then
$$
 R(k,u)=\frac{u}{2F(k)}\int_{u^2}^1 F'(ks)\,ds.
$$
We first prove that $F'>0$ and $H(z)=zF''(z)/F'(z)$ increases strictly. For $z=\pm r^2$, $r>0$, write $F'(z)=A_\pm(r)/(2r^3)$ with
$$
 A_+=r\sec^2 r-\tan r,\qquad A_-=\tanh r-r\operatorname{sech}^2 r .
$$
Both start at zero with positive derivative for $r>0$ in their domains. Here $2H=rA_\pm'/A_\pm-3$. The logarithmic derivative $rA_\pm''/A_\pm'$ is respectively
$$
 1+2r\tan r+\frac{2r}{\sin 2r},\qquad
 1-2r\tanh r+\frac{2r}{\sinh 2r}.
$$
The first increases and the second decreases. For example $\sin v-v\cos v$ and $v\cosh v-\sinh v$ increase from zero on the respective intervals. The same monotonicities hold for $rA_\pm'/A_\pm$. Indeed the reciprocal is $\int_0^1 A_\pm'(lr)/A_\pm'(r)\,dl$. Each ratio with $0<l<1$ has logarithmic derivative in $r$ given by the difference of the above slopes at $lr$ and $r$, divided by $r$. Reversing $r$ on the negative branch and using $F'(0)=1/3$, $H(0)=0$ proves the assertion.

Consequently $\partial_k\log F'(ks)=H(ks)/k$ increases strictly with $s$ for each sign of $k$. At zero the limit is $4s/5$. The logarithmic derivative of the integral is the mean of this increasing function weighted by $F'(ks)>0$. The mean over $[y^2,1]$ exceeds that over $[x^2,1]$. This proves the required ordering.

## Distances suffice without a common orientation

At each nonzero sample take the six pairwise distances of the reference and three probes, using the same probe identities. These are local simultaneous separations in the reference rest frame in the small-cloud limit. Raw light delays require a separate conversion. By the cosine rule they give $G_u=Y(u)^T Y(u)$ on the probe labels. Choose any invertible $L$ with $G_1=L^T L$. Then $Y(1)=O L$ for an unknown orthogonal $O$. Since $q(u,A)$ is positive definite,
$$
 \left(L^{-T}G_u L^{-1}\right)^{1/2}=O^T q(u,A)O.
$$
The same $O$ occurs for both samples. This recovers the two fractions and tensor up to one common orientation even when each set of distances is surveyed in a different frame. This construction still assumes a constant tide in a parallel transported frame. The positions of a fourth probe inferred in the basis of the first three must obey the same evolution. For related gravitational measurements see [Obukhov and Puetzfeld on gravitational compasses](https://arxiv.org/abs/1811.10474).

## What remains ambiguous

* **Isotropic response.** For any pair of scalar readings $0<a<b<1$, every $k$ in the allowed range works. Set $A=kI$ and use the respective inverses of $q$ in time. This ambiguity survives any finite list of ordered fractions when those dates are free. Directional contrast is essential.
* **Only three dates and no trace condition.** Even with distinct eigenvalues interior to the bound, a small change in the first fraction can be absorbed by changing each $k_i$. The unknown initial speeds can always be chosen to recover the same final separations. Thus within this design the extra date is necessary.
* **Units.** Rescaling $T$ while keeping $T^2 E$ fixed leaves the ratios unchanged. Motion of the reference, a varying tide, a rotation between readings or a reference frame supplied by a fitted chart need independent checks. Even a measured nonzero trace would require a separate field equation to infer its source.

[Replay](four.py) with `python3 -IBS four.py` in this directory. The numerical examples cover positive, negative and zero eigenvalues, a nonzero trace, both proposed calendars and an isotropic control. The inverse uses no trace target. This is an exact identification result for a proposed instrument. No curvature has been inferred from mere receipt counts.
