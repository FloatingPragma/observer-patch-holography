# OW-30 · From contact visits to a frequency prediction

**Scope**: One negative charge on a prepared six-cell guide. The
headline compares finite, unconditional binary probabilities on two
backgrounds. A separate bound assumes a repeated interior.

## Contact law and instrument

For one label 5 at seat $x$ among eleven labels 4, the link from $j$ to $j+1$ has electric
reading $E_j(x)=f_j+3[j<x]$ in thirds. Take $f=-1,0$ separately,
$f_j=f$ on even links and $-3-f$ on odd links, except $f_0=3+4f$.
With $H_x=\sum_j E_j(x)^2/108$ and $g=\pi/4$, the active pair $i,i+1$
has $d_i=(H_{i+1}-H_i)/2$, $u_i=\sqrt{g^2+d_i^2}$ and one-write matrix

$$
e^{-i(g+H_i+d_i)}
\left[\cos u_i\,I+i\frac{\sin u_i}{u_i}
\begin{pmatrix}d_i&g\\g&-d_i\end{pmatrix}\right].
$$

This exponentiates the electric diagonal plus $g(I-S)$, with $S$
swapping the labels and writing the link. At every idle position apply
$e^{-iH_x}$. Add 1597150000 to these names in path order, starting at
seat zero. Parentheses define cells.

    (1118 1119) (1117 1114) (1115 1113) (790 796) (785 1106) (1107 1105)

Each contact follows all earlier visits at either end. Left indices
in successive layers are $A=(0,4,8)$, $B=(1,3,5,7,9)$, $C=(2,6,10)$.
Repeat ABC. At a chosen write on a fresh copy, seat 6 records whether
it holds the negative label 5 or the neutral label 4. Every seat stays
occupied. A full period spans three continuing writes including waits.

On separate copies launch at 0 and retain the component at mirror
$j$ at its first possible hit, without renormalizing. Continue the
same schedule until the first home hit. Forward and reverse waits
between adjacent links sum to three, and the turning link repeats
after three. Thus the first joint hit is at $3j+1$. The product of
squared hop amplitudes on both legs, times the stay probability on
the next outward link if present, exceeds $2.3\times10^{-7}$ in
every case. Both records are needed for this test.

## Extract two observables independently

In the interior set $d=(2f+3)/72$, $u=\sqrt{g^2+d^2}$,
$a=\cos u+i d\sin(u)/u$, $b=g\sin(u)/u$, $p=b^2$.
Prepare three rays $v=(1,1)/\sqrt2,(1,i)/\sqrt2,(1,0)$ labelled X,Y,Z.
In cell $j$ set the desired pair after the first A to
$(-e^{ik})^j v/\sqrt6$, multiplying each seat by the phases
$\exp(i(0,d,d,0))$ repeated along the path. Supply the inverse first
A once at launch to achieve this. Only $k$ changes in a pitch scan.

After removing those phases and a common phase, the B step and the
following CA step act in this order as

$$
Y_k=\begin{pmatrix}a&-ib e^{-ik}\\-ib e^{ik}&\bar a\end{pmatrix},
\qquad X_d=\begin{pmatrix}a e^{id}&ib\\ib&\bar a e^{-id}\end{pmatrix}.
$$

The extra $e^{id}$ includes the idle electric phase. These interior
blocks reproduce all six sampled dates at seat 6. Through write 8 its
input paths only need complete interior contacts or the prepared output
of the initial A. The [finite check][block] compares every probability
with the twelve-seat evolution. A further period would require an end check.

* **Pitch.** At write $s$ let $r_s=12(P_X,P_Y,P_Z)-(1,1,1)$.
  The factor 12 comes from six cells and the binary projection. From
  the first row of $Y_k$, $z=r_{2,Y}-i r_{2,X}=2ba e^{ik}$.
  Take $\arg(z/z_0)$ against the zero-pitch trial.
* **Frequency.** Form $T_n$ with rows $r_{3n+1},r_{3n+2}$ and their
  cross product. A common two-component transfer $M=X_dY_k$ rotates
  the detector axes, so $T_{n+1}=T_n O$. Use $O=T_1^{-1}T_2$ and
  $\omega=\arcsin(\|O-I\|_F/\sqrt8)$ for $0\le\omega\le\pi/2$.
  This is half the rotation angle. Check orthogonality, determinant
  one and $T_0 O=T_1$ separately. A common phase is invisible.
* **Calibration.** Launch sharply at 6. Return probabilities $R,T$
  at 4 and 7 give $p=1-\sqrt R$ and
  $h=\sqrt{((1-p^2)^2-T)/(8p(1-p))}$. Indeed the constant spatial
  coefficients of $M_{11}$ and $(M^2)_{11}$ are $a^2e^{id}$ and
  $2h a^2e^{id}+p^2-1$, where $h=\mathrm{Re}(a^2e^{id})>0$ on these
  settings. Set $\delta=\arccos(h+p)$. For colour 2 among labels 1,
  use $E_j=j+1$ regardless of placement. Equal charges give $d=0$,
  $\delta=0$. Expanding $\cos\omega=1-p(1-\cos k)$ at zero gives
  $c^2=p$. The separate sharp $R=1/4$ therefore gives
  $c^2=1-\sqrt R=1/2$ in cells and periods.

## Predictions and uncertainty

Half the trace of $M$ gives $\cos\omega=\cos\delta-p(1-\cos k)$.
This discrete prediction agrees with the measured $\omega$ to
$10^{-12}$ radians. For the separate massive-wave comparison evaluate
$e=\omega^2/(\delta^2+c^2 k^2)-1$. The [receipt](RECEIPT.json) gives
$|e|<0.00026$ at the twelve nonzero settings through $|k|=0.1$ and
$e<-0.0048$ at all four $|k|=0.4$ settings.

Under absolute probability error $10^{-9}$, each axis shifts by
at most $12\sqrt3\,10^{-9}$, each frame by less than $51\times10^{-9}$.
The unperturbed smallest singular value exceeds 0.999, as does $|z|$.
The [error check][error] bounds both angle errors by $4\times10^{-8}$
radians and the gap error by $8\times10^{-8}$. Substituting worst endpoints,
including $2\times10^{-9}$ on $c^2$, preserves both inequalities.
This is a sufficient precision assumption on rates with fixed apparatus.
No shot count is inferred.

For the ideal repeated interior only, $H(t)=\omega^2$, $t=k^2$ gives
$H'(0)=p\delta/\sin\delta$, which differs from $1/2$. The
[quadratic bounds][band] enclose $H''$ between −0.044 and −0.040
on $[0,0.01]$ and verify the small-band tolerance between samples.
No extrapolation in duration or proper length enters the headline.

## Implementation and challenges

| Calculation | Pinned v5 source | Offline [headline.py](headline.py) |
|---|---|---|
| Names, layers and local blocks | [Registration and guide][guide] | `register`, `energy`, `step` |
| Launch, counts and joint hits | [Terminal bank][bank] | `moving`, `sharp`, `echoes` |
| Pitch, clock and calibration | [Decoder][decoder] | `signed`, `timing`, `invert` |
| Comparison and errors | [Scan][scan] and [tests][error] | `study`, `bounds`, `ideal_band` |

The [independent review][review] checked the late single-contact change
and the loss of the fringe under position copying or electric phases
alone. The [offline tests](test_headline.py) also invert the rotation
by its trace and reject altered inputs. [Replay commands](DATA.md) ·
[Premises and limits](PREMISES.md) · [Atlas][atlas] decodes the embedded
binary probabilities. Reverse pitch and select 0.4 to expose the miss.

[guide]: https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/openwave/row_30/wave.py#L15-L90
[bank]: https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/openwave/row_30/wave.py#L92-L128
[decoder]: https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/openwave/row_30/wave.py#L131-L152
[scan]: https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/openwave/row_30/wave.py#L155-L203
[block]: https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/openwave/row_30/test_wave.py#L56-L99
[error]: https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/openwave/row_30/test_wave.py#L101-L130
[band]: https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/openwave/row_30/test_wave.py#L133-L152
[review]: https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/openwave/row_30/REVIEW.md
[atlas]: https://floatingpragma.ai/experiments/reciprocal-seam-v5-openwave-30.html
