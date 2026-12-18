# Why two frequencies survive the removal of the boundary

**2a · Comparison theorem.** On the [repeated guide](README.md)
one can ask about charge alone or compare it with a neighbouring
load report. Both questions distinguish a superposition of two
bound lines from their incoherent mixture, for a suitable relative
phase. The lines disperse, so an envelope can move. This proof
uses the exact law on an unlimited line. It gives no minimum
length for a finite implementation.

[Relative walk](walk.py) · [Exact calculation](crossing.py)
· [Trial vectors](trial.py) · [Interval checks](enclose.py)

## One return

Write $x=2j+p$ for the charged seat and $y=x+r$ for the
vacant seat. Separate the factor $e^{iKj}$, where $K$ is
the phase per two seats. In this fibre use the square
summable amplitudes on $p=0,1$ and nonzero integer $r$.
A move by $d$ two-seat units contributes $e^{-iKd}$.
Each matching uses the charged gate, in even and odd order,

$$
A_h=e^{-i(g+h)}
\left[\cos w\,I+i\frac{\sin w}{w}
\begin{pmatrix}h&g\\g&-h\end{pmatrix}\right],
\quad w=\sqrt{g^2+h^2}.
$$

The neutral gate is $A_0$. On a common bond apply just
$A_h$ to the two orientations. Call the even and odd visits
$E,O$ and multiply by $R(p)=e^{-i(m-2)hp}$ after each.
Then $U=RORE$. The only translation of $j$ is in the odd
visit. The first two $K$ derivatives have norm at most one.
In each odd block only the charged hop changes $j$, by one,
and its off-diagonal part has norm at most one, also when
tensored with the neutral gate. The operators are analytic
in $K,h$ locally in operator norm.

Extend to coincidences by a separate phase $e^{-2imhp}$ at
$r=0$. As a control $V$, allow both marks to pass independently
on every bond, including coincidence. These are unitary.
The difference $U-V$ has input support $|r|\le3$ because
each visit changes separation by at most two and a common
bond requires distance at most one.

## The exact crossing

At $K=\pi,h=0$ the two currents have return eigenvalue
$z_*=(3-4i)/5$. For $s=\pm1/\sqrt5$ the following pair
of amplitudes lists parities in order. Divide by $\sqrt{10}$.

$$
\begin{aligned}
u_s(1)&=(1,(-1+2i)s),\\
u_s(2)&=(1+s+i(1+3s),\, -1+s-i(1-3s))/2,\\
u_s(r+2)&=is\,u_s(r)\quad(r>0).
\end{aligned}
$$

Set the coincidence amplitude to zero. At negative offsets
exchange the two marks, multiplying by
$(-1)^{\lfloor(p+r)/2\rfloor}$ and using parity $(p+r)\bmod 2$.
The [symbolic calculation](crossing.py) substitutes these
values at every output $|r|\le6$. For larger offsets the
same equations repeat up to the geometric factor, since the
inputs are within four and none of the relevant visits can
meet on a common bond there. More explicitly, on shifting
an output of magnitude five or six two places outward, a
path reaching that output from a common bond would need to
increase the separation from one to at least five in one
remaining visit. This is impossible. All contributing paths
are the translated separated paths.

For matrix elements at input magnitude five and six, all
outputs have the same sign as the input. Summing successive
two-seat shifts outward gives the factor $1/(1-st)$ for
currents $s,t$. The exact Gram matrix is the identity.
In order of increasing $s$, put $D=\operatorname{diag}(s)$
and $Y=\left(\begin{smallmatrix}0&-i\\i&0\end{smallmatrix}\right)$.
Projecting $i\bar z_*\,dU$ gives

$$
D\,dK + (mI+\beta Y)\,dh,\qquad
\beta=\frac{m-2+8/\pi}{3\sqrt5}.
$$

Here $A'_0=-iA_0+i(1-i)\operatorname{diag}(1,-1)/(2g)$.
The code retains $1/g$ and $m-2$ as independent symbols.
The even-charge projector compresses to
$I/2+D/2-Y/(6\sqrt5)$. Thus the charge question can see
the mixing of opposite currents.

The isolation check below proves the eigenspace has dimension
two. Integrating the resolvent around its isolated cluster
gives a locally analytic two-dimensional projection. Project
the two currents into it and orthonormalize there. The change
of basis cancels in first order because $U$ is scalar on the
original pair. Taking the local phase logarithm gives a
Hermitian matrix with the displayed differential. The
eigenvalue error is at most the norm of the second-order
remainder. With $k=K-\pi$ and eigenvalues $e^{-i\theta}$,

$$
\theta_\pm=\arg(\bar z_*)+mh
\ \pm\sqrt{k^2/5+\beta^2 h^2}+O(k^2+h^2).
$$

This describes a crossing opened by the electric price.
The control currents have slopes $\pm1/\sqrt5$ per
two-seat unit. The table uses direct enclosures at the
actual fields, independent of the asymptotic remainder.

## Lines at the supplied fields

At $K=\pi$, angles in radians per list have error below
$10^{-9}$ and second derivatives with respect to $K$ below
$0.001$ in absolute error. Each interval contains one
simple line.

| $m$ | $C$ | Lower angle | Upper angle | Lower curvature | Upper curvature |
|---:|---:|---:|---:|---:|---:|
| 4 | 1 | .972348832 | .991145139 | −21.219 | 21.210 |
| 5 | 1 | .983621665 | 1.006533662 | −17.385 | 17.370 |
| 4 | 3 | 1.056223604 | 1.111898951 | −7.022 | 6.933 |
| 4 | −1 | .861237721 | .880034028 | −21.219 | 21.210 |

For each eigenvector the probability of $|r|\le3$ exceeds
.84. Between the two vectors the absolute matrix element
of even charge exceeds .222. For even charge with a vacancy
one seat to the right it exceeds .094. In an equal coherent
superposition such an element $B$ contributes
$\operatorname{Re}(B e^{i\phi-i t(\theta_+-\theta_-)})$
after $t$ lists. The supplied phase $\phi$ selects the
quadrature. A mixture has no such term.

The matching matrices are symmetric in real space.
Transposition reverses $K$ and the order of factors.
Cyclic permutation then gives the same spectrum at $-K$
by similarity. Each simple line is therefore stationary
at $\pi$. Its nonzero curvature yields an open arc with
nonzero velocity on either side. By continuity the close
probability on a sufficiently small arc stays above .84.
A smooth normalized envelope in just one such arc has
close probability above .84 at every integer return by
Parseval, since summing over $j$ removes the cross terms
between different $K$. Its mean $j$ changes per return by
the envelope average of $\theta'$ by differentiating
$e^{-it\theta}$ in the Fourier representation of position.
This proves moving bound packets, allowing spreading of
their centres. A single fixed $K$ describes a fibre,
not a normalizable laboratory preparation.

## Error bounds on the full relative line

All distances below are complex chord distances. In the
independent control, Fourier transform the two positions
separately. Their momenta add to $\pi$ modulo a turn. At
momentum $q$ the charged factors have eigenvalues
$e^{-i(2g+mh)}(T\pm i\sqrt{1-T^2})$, where

$$
T=\operatorname{Re}\left[(\cos w+ih\sin(w)/w)^2
e^{i(m-2)h}\right]-(g\sin(w)/w)^2\cos q .
$$

This follows by taking the half trace after removing the
determinant phase. The neutral factor uses $h=0$ and
$\pi-q$. Test every product at 512 equally spaced
momenta, using cosine symmetry. Each factor changes in
operator norm by at most the change in momentum, as for
the odd visit above. The product thus moves by at most
$2\pi/512$ to the nearest grid point. A unit vector at
an eigenvalue of one unitary has residual in the other
at most this norm difference. Normality gives the same
bound on distance to its spectrum. After this allowance
the code verifies distance above .075 from each trial
point $z$, including $z_*$.

Let $P$ extract the fourteen coordinates with $|r|\le3$.
For the exact crossing use rank $d=2$, otherwise $d=1$.
Trial columns $G$ are zero beyond radius 96. Check

$$
\|(V-z)G-(U-V)P^*\|_F<10^{-10}.
$$

Extend the output by four offsets on both sides, so this
includes the entire omitted tail. Form $Y_0=G+P^*AB$ with
$A,B$ of inner dimension $d$. Singular vectors merely
suggest the entries. A ball matrix inverse verifies

$$
1+\|Y_0\|_F\|(I+PY_0)^{-1}\|_F<250 .
$$

This bounds the inverse of $I+Y_0P$ by writing it as
$I-Y_0(I+PY_0)^{-1}P$. If the spectral subspace of $U$
within .0002 of $z$ had dimension above $d$, choose a
unit vector $v$ there killed by $BP$. Applying $V-z$ to
$(I+Y_0P)v$ gives norm at most $.0002+10^{-10}$ by the
residual bound. Division by .075 contradicts the inverse
bound. The auxiliary coincidence phases lie outside every
tested disk. This proves the upper multiplicity bound,
including against continuous spectrum.

For each nonzero price the trial $x$ has squared norm
within $10^{-12}$ of one and full residual below $10^{-13}$.
Hence there is spectrum within $2\,10^{-13}$ and the
upper bound gives one eigenvalue $\lambda$. Its normalized
vector $v$ differs from $x$ after phase choice by less than
$1.1\,10^{-9}$, by projecting off the disk and using
the .0002 separation. The trial angle lies within
$9\,10^{-10}$ of the tabulated centre. Trial close weights
exceed .8401 and the two signal margins exceed .0001.

Finally the trial derivative $w_1$ has norm below 25,
$|\langle x,w_1\rangle|<10^{-10}$ and
$\|(U-z)w_1+U'x\|<10^{-10}$. Replacing $x,z$ by
$v,\lambda$ gives residual below $1.3\,10^{-9}$.
The exact derivative in the orthogonal gauge satisfies
$(U-\lambda)v'=-U'v$ by stationarity. Divide by
$.0002-2\,10^{-13}$ off the line and add the parallel
component below $3\,10^{-8}$ to get
$\|w_1-v'\|<7\,10^{-6}$. The resulting error in

$$
-\operatorname{Im}\left[\bar\lambda
\langle v,U''v+2U'v'\rangle\right]=\theta''
$$

is below $2\,10^{-5}$ by the two derivative norm bounds.
The interval calculation is within .0007 of the displayed
curvature before this allowance. All enclosure tests use
100-bit balls on the analytic gates. Floating point solves
supply trial vectors only.
