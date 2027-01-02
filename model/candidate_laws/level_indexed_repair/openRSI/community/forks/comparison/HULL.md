# Which view at 33 distinguishes two surfaces?

**2a and 2b · A held-out comparison for [ADVANCE](ADVANCE.md).** Suppose 33 independently confirms all three distances to 96, 38 and 0 in the proposed work chart. Grant even the volume, the direct distances from 38 to the other two neighbours and the projected area viewed along each arm. Two common rules still fit. **They predict opposite changes of boundary area from A to D.** One more yes or no observation suffices under those hypotheses. Does 33 see 96 and 0 less than a right angle apart?

[Replay](hull.py) the signed purchase suffixes with `python3 -IBS hull.py`. For each priority we match issues and receipts on the seventeen local books, verify the three advances per turn and solve for the four by four response $W$ on each of A through D. Each worker counts turns of three issues. We use no reweighted entrance counts. These books measure work. Neither the independent distances nor the extra angle have been measured.

## The missing distance

Assume a Euclidean spatial survey in each panel and use the [least-volume centred ellipsoid](../../../../experiments/tidal_shape/reply_area/three/SURFACE.md) enclosing the three neighbours. Put their displacements from 33 in the columns of $F$ in the order 96, 38, 0. One proposed Gram matrix is
$$
 G_{ij}=W_{33,33}+W_{ij}-W_{33,i}-W_{33,j},\qquad
 F^TF=G=\begin{pmatrix}b&x&z\\ x&a&y\\ z&y&c\end{pmatrix}.
$$
The five distances fix all entries except $z$. At fixed $V=\det G$, the equation
$$
 V=abc+2xyz-az^2-by^2-cx^2
$$
has two roots $z$ and $z'=2xy/a-z$. The second completion uses this other root on **every** panel. The positive leading minors are unchanged. Equivalently rotate the 0 branch around the 33 to 38 axis, changing the angle between the two transverse projections from $\phi$ to $\pi-\phi$. Even signed volume agrees. Only the unmeasured direct squared separation $L=b+c-2z$ between 96 and 0 changes among the six distances.

Removing 33 separates the active workers into three branches. The rotation preserves every distance on a worker link, so times determined solely by such distances, local clocks and fixed local delays cannot separate these completions. The route through 33 measures no direct segment from 96 to 0. Collector 136 contributes no returning worker comparison. Even a point collector can lie farther along the rotation axis if no bearing has located it. This argument concerns constraints from link distances. It does not assume the observed issue clocks already admit a travel-time geometry, or exclude additional angular information from a calibrated port instrument.

## Opposite signs at the same volume

Write $T=\operatorname{tr}G$ and $Q=ab+bc+ca-x^2-y^2-z^2$. Use primes for the other rule. All four panels have $V=1/5$. They keep $T$ and hence the [squared support integral](MASKS.md#6-a-common-area-integral-and-a-correction-one-can-test) exactly unchanged between rules. They do **not** keep $Q$.

| Panel | $Q$ | $Q'$ | $L$ | $L'$ |
|---|---:|---:|---:|---:|
| A | 1.0961246122 | 1.1243688252 | 0.8817853369 | 1.4311840106 |
| B | 1.1000362800 | 1.1291947642 | 0.8000967468 | 1.5000205577 |
| C | 1.1051262052 | 1.1336690484 | 0.7665059270 | 1.5321260938 |
| D | 1.0960679222 | 1.1244572278 | 0.8767391733 | 1.4350834872 |

Values are rounded down within $10^{-10}$. The [Gaussian integral for area](../../../../experiments/tidal_shape/reply_area/three/SURFACE.md#why-the-curved-surface-shrinks) applies to either positive matrix. Without assuming a unit eigenvalue it reads
$$
 \mathcal A=\pi\int_0^\infty(1-D(t)^{-1/2})t^{-3/2}\,dt,\qquad
 D(t)=\det(I+t\operatorname{cof}G)=1+Qt+VTt^2+V^2t^3.
$$
The replay checks $5/3<T<2$ and $1<Q,Q'<6/5$. Hence $(1+t/3)^3\le D(t)\le(1+2t/5)^3$ for $t\ge0$ throughout the rectangle. Differentiation under the integral is justified by these same bounds. At fixed $V$ they give
$$
 \mathcal A_Q\ge\frac{\pi}{2}\sqrt{5/2}\,B(1/2,4)>9/4,\qquad
 0<\frac{\mathcal A_T}{\mathcal A_Q}
 =V\frac{\int_0^\infty t^{1/2}D^{-3/2}\,dt}{\int_0^\infty t^{-1/2}D^{-3/2}\,dt}
 \le\frac{\sqrt{6/5}}{10}<0.11 .
$$
Here $B(1/2,4)=32/35$ and $B(3/2,3)=B(1/2,4)/6$. From A to D both $T$ and $Q$ decrease for work. For the other rule $\Delta Q'>0.0000884$ and $-0.000057<\Delta T<0$. Integrating on the segment proves $\Delta\mathcal A' > 0.00018$. The two rules therefore disagree even on the sign of an area response to the same change of advances.

## A comparison without length units

For projected area $P$ normal to the direction of $Fu$, the ellipsoid gives
$$
 P(Fu)^2=\pi^2\frac{(Fu)^T\operatorname{cof}(FF^T)Fu}{|Fu|^2}
        =\pi^2 V\frac{|u|^2}{|Fu|^2}.
$$
Thus **each** projected area along an individual arm is blind to the choice, as is every view using a fixed combination of arms within either measured pair. Use instead one projection normal to the direct segment joining 96 to 0. Divide its squared area by that for the 33 to 38 arm,
$$
 R=\frac{P(F(e_1-e_3))^2}{P(Fe_2)^2}=\frac{2a}{L}.
$$
Over the entire advance range $0\le\gamma_\ell<2$, **$R>1.375$ for work and $R'<0.95$ for the other rule.** Absolute error at most 0.20 in this ratio suffices at threshold 1.15. This proposed observation requires independent access to the boundary and mixed direction. Computing both projections from work would only replay the hypothesis.

Here are explicit bounds. Let $p,q,r$ denote the [three branch responses](ADVANCE.md#which-reports-count) in arm order, $S=3-p-q-r$. Their formulas give
$$
 3/8<p<2/5,\qquad 4/9<q<2/3,\qquad 3/8\le r<1/2,\qquad 43/30<S<15/8.
$$
By the work formula
$$
 z=\frac{(1-p)(1-r)}S>\frac4{25},\qquad
 z'=z\frac{(1-q)^2-qS}{(1-q)^2+qS}<-\frac1{20}.
$$
This proves the angle test. Also $L=p+r+(p-r)^2/S<0.92$ and $L'=p+r+((1-p)^2+(1-r)^2)/S-2z'>1.17$. A calibrated direct squared range with error at most 0.08 suffices at threshold 1 in the work unit.

For the ratio put $d=1-q$, $w=2-p-r$, $u=p-r$, $E=d+qw$. Then $S=d+w$, $a=E/S$, $11/10<w<5/4$, $|u|<1/8$ and $47/45<E<7/6$. Substituting $z$ and $z'$ gives
$$
 R=\frac{2E}{(d+w)(2-w)+u^2},\qquad
 R'=\frac{2E^2}{2E^2+dw(2E-S)+d^2u^2}.
$$
The first denominator is below $(5/9+11/10)(9/10)+1/64$ since $(d+w)(2-w)$ decreases in $w$. For the second, $dw>11/30$ and $2E-S=w+d(1-2w)>5/12$. These bounds give the stated margins.

## Can the installed gateway labels supply the angle?

The [three gateways](../../../../ports.py) occupy one triangular face in the supplied icosahedral chart. Using the corresponding regular icosahedron vertex directions as physical bearings would predict cosine $1/\sqrt5$ for every pair, by the unit-radius normalization of adjacent vertices $(0,1,\varphi)$ and $(1,\varphi,0)$ with $\varphi=(1+\sqrt5)/2$. Neither completion admits that transfer. For response $r_i$ each work cosine is the product of two factors
$$
 \frac{1-r_i}{\sqrt{(1-r_i)^2+r_iS}}.
$$
Each squared factor is less than $(5/8)^2/((5/8)^2+(3/8)(43/30))=125/297<1/\sqrt5$. Hence the cosine is smaller, and substituting $z'$ reduces its magnitude still further for the affected pair. The installed port assignment alone supplies no measured map to physical bearings.

A successful test would resolve these two geometric completions. The ellipsoid, the five distances and the volume would remain assumptions until independently checked. Neither an entropy selection rule nor gravitational stationarity follows from a choice between the two.
