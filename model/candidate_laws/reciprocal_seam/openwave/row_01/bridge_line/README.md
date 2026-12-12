# Which product changes the bridge phase?

[What the clock actually requires](CLOCK.md) · [Cancel a common unknown background](OFFSET.md)

**Three return probabilities at each of two settings suffice to identify
one silent product in the specified bridge apparatus.** This comparison
uses no visitor price, charge meter or measured phase. To turn a phase
equality into an electric zero it needs a calibrated opening and a
condition on the phase gain. The registered writer supplies the response
used to calculate the probabilities.

[Design](DESIGN.md) · [Algebra and replay](check.py) · [Record](readings.json)
· [Independent five-word calculation](test_bridge_line.py) · [Price experiment](../bridge_price/)

## What the pair reads

Use Level 3 of release `20261203-electric-seams-v1`, seed 2026120113,
manifest SHA-256
`3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`.
The archive fixes the chart and strict contacts. The following readings
are calculated on prepared copies. On the small side of the bridge,
726 has two leaves, 727 and 732. A face circulation cannot change the
bridge reading. Leave 727 vacant and set 732 to a vacancy or a colour.
Use the matched exterior balance of the price experiment.

The three words at **726 and 1049**, in that order, are blank (0,6),
first (4,5) and second (5,4). Each written word includes the equal
coherent combination of its two private collar coins and the
corresponding seam shift. The probe starts on the **second** word.
One cycle is one matched continuing record with the free field step,
then the booked coherent echo. On separate copies after $n=1,2,3$
cycles count the fraction $p_n$ ending in either blank or first.
All results enter the denominator. Initializing this probe, keeping
the coins private and choosing the echo on its unused direction are
supplied operations. Ordinary service alone makes no such comparison.

The OW-23 stationary bridge producer orders each coin's words by
absolute electric shift. On its fixed table this agrees with putting
label 5 at the former vacancy in word two. The reverse contact
100–103 has blank (6,0), first (5,4) and second (4,5).
The replay verifies both signs of the strict amplitude on both coins.
Every changed assignment keeps the material order fixed, even when
the larger shift changes sides or the two shifts tie.

## A test using locations alone

Write $a,b$ for the two unit phases relative to blank. With the sign
of blank chosen to absorb the reversed orientation, one cycle is
$$
 U=J_s\operatorname{diag}(1,a,b),\qquad
 J_s=\begin{pmatrix}
 0&1/\sqrt2&-1/\sqrt2\\
 1/\sqrt2&s/2&s/2\\
 -1/\sqrt2&s/2&s/2
 \end{pmatrix},\quad s=\pm1 .
$$
For $p_n=1-|(U^n)_{33}|^2$, multiplication gives
$$
 p_1=3/4,\quad p_2=1-|2+a+b|^2/16,\qquad
 R=p_1p_3-(p_2-p_1)^2
 =\frac{|a-1|^2|a+b|^2(4+2\operatorname{Re} b)}{64}.
$$
The symbolic check replaces conjugates by inverses. Thus **$R=0$
and $p_2<3/4$ force $a=1$**. Antipodal phases $a=-b$ would give
$p_2=3/4$. With $a=1$, $p_2=0$ also implies $b=1$.

The zero means that one oscillation describes the location counts.
Indeed, expanding the squared return in eigenphases gives a positive
sum of $1-\cos(n\theta)$ over phase differences. Weight each term by
its contribution to $p_1$ and normalize. Then $R/p_1^2$ is the
variance of $1+2\cos\theta$ by the double and triple angle identities.
Even an unresolved mixture of fixed splits obeys
$R_{\rm mix}=\mathbb E R+\operatorname{Var}(p_2)$ since $p_1$ is
common. Exact zero with the strict inequality therefore applies to
every component of positive weight.

## Two openings remove the ambiguity of full turns

Let $u,v$ be the unknown responses of 4 and 5 relative to vacancy,
$u+v=d\ne0$. Assume the opening bridge readings are $x=0,c$ with the
same nonzero colour $c$ on the second preparation. With the
[seam-local c4 phase](../../../SPEC.md#declared-construction), take
$a=\exp[-ig(u^2+2xu)]$ and similarly $b$ with $v$. This uses one common
gain, no unknown background offset, no additional sector phase and
no material energy phase. The one-record value is $g=h/(2\kappa)=1/108$.

If the test gives $a=1$ at both settings, then
$gu^2=2\pi m$ and $gcu=\pi n$ for integers $m,n$.
For $g>0$ and $u\ne0$ this gives $gc^2/\pi=n^2/(2m)$.
Thus **$gc^2/\pi$ irrational forces $u=0$ over all real splits**.
This holds at the specified $c=1$ and $g=1/108$. For mixtures the
same response distribution must apply at both settings. On a bounded
range $|gu^2|<2\pi$ the vacant setting alone suffices. Additivity
then gives $v=d$. The [separated charge argument](../CHARGE_SECTOR.md)
requires the same responses throughout the later services and cuts.

The fixture's one-record vacancy and colour $p_2$ values are
0.0013013299873 and 0.0001446666234. The exact phases in the simulation
have $a=1$, with $b$ equal to $e^{-i/12}$ and $e^{-i/36}$ respectively.
All 36 rounded jump triples agree with the formula to within
$4\times10^{-13}$ per probability. Rounded counts alone cannot prove
an exact zero. For absolute errors at most $\epsilon$ on probabilities
in $[0,1]$, the error on $R$ is at most $6\epsilon$.

For a fixed split, let $R_x^+$ and $p_{2,x}^+<3/4$ be certified
upper bounds at the two settings. Then
$$
 |a_x-1|\le L_x=\frac{\sqrt{32R_x^+}}{4\sqrt{1-p_{2,x}^+}-2}.
$$
Indeed $|a+b|\ge |2+a+b|-2$ and $4+2\operatorname{Re} b\ge2$.
If $|2gcu|\le\pi$, the chord bound on that interval gives
$|u|\le\pi(L_c+L_0)/(4g|c|)$ by comparing the two phases.
For unbounded real responses the exact irrationality argument gives
no uniform separation at finite resolution.

| Fixed $(u,v)$ in thirds | $R$ with vacancy | $R$ with colour |
|---|---:|---:|
| $(0,-3)$ | 0 | 0 |
| $(-3,0)$ | .00259814 | .00028928 |
| $(-3/2,-3/2)$ | .00016274 | .00001808 |
| $(-3/4,-9/4)$ | .00001016 | .00002826 |
| $(-2,-1)$ | .00051424 | 0 |
| $(3/2,-9/2)$ | .00016068 | .00088368 |

These are changed electric assignments with the same parent. Copying
the order after each cycle instead gives $R=1/2$. If $g=2\pi/5$,
$(5,-8)$ and $(0,-3)$ give identical phases at both settings and hence
identical counts for every wait. An arbitrary unit phase $s$ on the
unused echo direction replaces $a,b$ by $s^2a,s^2b$ in this test,
as conjugation of $sU$ by $\operatorname{diag}(s,1,1)$ shows.
The two signs tested here both give $s^2=1$.

The bridge charts and echo alone impose no zero on $R$. The calculated
rates use the [electric assignment](../../../electric.py). Independent
selection of the silent response is missing.

Run from the research repository. For an optional check, place
`--peer` after `"$m.check"` to compare the separate OW-23 stationary bridge bank when available.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_01.bridge_line
p=model/candidate_laws/reciprocal_seam/openwave/row_01/bridge_line
.venv/bin/python -B -W error -m "$m.check" | diff - "$p/readings.json"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider "$p"
~~~
