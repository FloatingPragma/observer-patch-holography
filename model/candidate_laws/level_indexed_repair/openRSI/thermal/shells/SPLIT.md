# A longer gap between the middle two readings

**2a · Conditional clock bound.** An observer can distinguish four dates by four different certain answers on separately stopped copies. Suppose the first and last gaps have the same duration and the middle gap is longer. Then the total time $T$ and mean excitation $E$ obey

```math
 \boxed{ET/\hbar>18\pi/7.}
```

The four readings suffice. The bound uses no comparison with a fifth date. In fact **any unequal spacing** obeys this strict bound, as the last section shows. Equal gaps allow the smaller value $9\pi/4$ by the [four-reading theorem](../../phase_marks/SIX_READINGS.md#the-sharp-bound).

## What the clock must do

Use one fixed passive measurement on the same autonomous evolution up to each reproducible date. Supply no stop index or date to the detector. Count all timing, control, signal, memory and power resources in the time-independent generator $H$ bounded below by $E_0$. Take $E=\langle H-E_0\rangle$ finite in the energy units conjugate to the observer's time. Distinct certain answers have orthogonal supports, so $E>0$.

Write the gaps as $l,h,l$ in units of $\hbar/E$, with $0<l<h$. Then $ET/\hbar=2l+h$. Put $X=(H-E_0)/E$ and $F(v)=\langle e^{ivX}\rangle$ in the initial spectral law. We have $X\ge0$ and $\langle X\rangle=1$. Autonomy and orthogonality give zeros of $F$ at

```math
 l,\quad h,\quad h+l,\quad h+2l.
```

Indeed, cancel the common earlier evolution in the overlap of each pair of translates. A mixed input can be purified with an idle reference.

## Proof

Suppose $2l+h\le18\pi/7$. The [single-gap bound](../../phase_marks/PERIOD.md#a-finite-word-fixes-three-minima) gives $l\ge\pi/2$. The [unequal split bound](../../phase_marks/SIX_GAPS.md#three-zeros-from-an-unequal-split) gives $l+h>2\pi$ from the first three zeros. Subtracting gives $l<4\pi/7$. Thus

```math
 \frac52<\frac{2\pi}{l}-1<\frac hl\le\frac{18\pi}{7l}-2\le\frac{22}7 .
```

Put $x=lX$ and $y=(h-3l)X$. We have $x\ge0$ and $|y|\le x/2$. Define

```math
 D(x,y)=x+1.30\cos x+\sin x+0.22\cos(3x+y)+0.26\cos(4x+y)+0.05\cos(5x+y).
```

The four zeros give $\langle D\rangle=l$. The certificate below gives $D>1.8$ throughout the sector. This contradicts $l<4\pi/7<1.8$.

### Integer certificate

For $x\ge4$ the first cosine and sine together have amplitude $\sqrt{2.69}<1.65$. The remaining terms after them cost at most $0.53$ in absolute value, so $D>1.8$.

For $0\le x\le4$ use the vertices $(i/8,j/16)$ for $0\le i\le32$ and $-i\le j\le i$. The [replay](split.py) computes the Taylor polynomials for sine and cosine through degree 96 at every required argument. These arguments lie in $[0,22]$. Each absolute error is at most $22^{97}/97!<10^{-15}$. The coefficient magnitudes sum to $2.83$, so the total error is below $3\cdot10^{-15}$. Multiplication by $100\cdot16^{96}\cdot96!$ clears all denominators. The smallest polynomial value of D on the 1,089 vertices exceeds $1.829$ and occurs at $(i,j)=(24,-11)$.

The two edges $y=\pm x/2$ follow grid diagonals. Triangulate the cells inside the sector, with coordinate widths at most $1/8$ and $1/16$. Termwise differentiation gives

```math
 |D_{xx}|\le9.69,\qquad |D_{xy}|\le1.95,\qquad |D_{yy}|\le0.53 .
```

At any point in a triangle take barycentric weights on the vertices. Taylor expansion about the point cancels the weighted linear terms. Each coordinate variance is at most one quarter of its squared width, by measuring from the midpoint. Cauchy–Schwarz bounds the mean absolute cross term by the geometric mean of these variances. The error from linear interpolation is therefore less than

```math
 \frac{10+2\cdot2/2+1/4}{8\cdot8^2}=\frac{49}{2048}<0.024 .
```

Subtracting both errors leaves more than $1.8$.

## All other unequal spacings

Write the gaps as $a,b,c$ in the same units.

* If exactly two adjacent gaps agree, their common length is at least $2\pi/3$ by the [equal-spacing bound](../../phase_marks/PERIOD.md#a-finite-word-fixes-three-minima). An adjacent unequal pair costs more than $2\pi$. The total exceeds $8\pi/3$.
* If all three differ, then $a+b$ and $b+c$ each exceed $2\pi$. Also $a+c>16/3$ by the [two-zero bound](../../phase_marks/QUARTERS.md#two-distinct-zeros). Adding and halving gives a total above $2\pi+8/3$.
* If $a=c>b$, then $a+b>2\pi$ implies $a>\pi$. The total exceeds $3\pi$.

All three bounds exceed $18\pi/7$. The only remaining unequal case is $a=c<b$, proved above. Thus an upper budget $ET/\hbar\le18\pi/7$ forces **all three gaps equal** under the exact detector assumptions. Matching numbers of postings alone do not establish the durations.

Run `python3 -IBS split.py` here for the certificate and case arithmetic. The [earlier replay](../../phase_marks/six_gaps.py) verifies both unequal-gap lemmas.
