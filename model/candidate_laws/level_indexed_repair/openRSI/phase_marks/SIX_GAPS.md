# The sharp cost of six receipt gaps at W

**2a and 2b · OW-03 calibration · whole Level 0 opening 5007.** W can distinguish six positions in a repeating response by deciding when to ask a question. Suppose one autonomous quantum device predicts those responses from the undisturbed release. Write E for its mean excitation above a fixed lower bound and T for the elapsed time from one marked receipt to the sixth following receipt. Then

$$
 \boxed{ET\ge5\pi\hbar.}
$$

**If the six elapsed intervals are unequal, $ET/\hbar>5\pi+0.028$.** No equal spacing or return to the starting preparation is assumed. The minimum is attainable for the early response menu on a fixed bid. The proof uses a bound for three distinct readings at unequal spacings that is useful on its own.

[Signed releases and probe](../../openwave/anchor_test/full_opening/release/early/README.md) · [Integer replay](six_gaps.py) · [Equal spacing](PERIOD.md#a-finite-word-fixes-three-minima) · [Two distinct zeros](QUARTERS.md#two-distinct-zeros)

## Which comparison distinguishes the positions?

Use worker 35, W. After clearance pay 25 and then the bidder once each, clearing after each payment. Release 96 or 102 units at each of 0 and 1 together. Fix the bid, amount and priority. At a position just after W receipt i, on a fresh copy wait d further receipts at W, then add three units at W. Here $25\le i\le36$ and $0\le d\le5$. Each relevant free receipt forms its own intake. For each of the first five new receipts after the grant, report whether it shares an intake with another payment. An intake is a run of receipts unbroken by an issue. Wait for the closing issue. Forget all indices and payer names in the answer.

Even the **second bit** suffices. The [replay](six_gaps.py) checks the unchanged W prefixes and the five-bit reports on 48 free releases and 864 single interventions. Across pulse dates 25 through 42 each six-entry response repeats three times. The second-bit words include 011000 on bid 10, 001000 on 3, 001010 on 23 and 111001 on 16. Within every fixed preparation, for each pair of positions one through five receipts apart there is a **common choice of d** giving opposite answers. This checks 45 pairs on each preparation. Positions six apart give the same answers to all six questions in this menu.

For the physical implication, require the positions to be reproducible dates of one free evolution with a time-independent Hamiltonian H. Include all memory, controls, timing and outside records used by the predictor. For any fixed d the delayed intervention and its answer must implement one measurement on the predictor at the starting position. It may use independent resources prepared alike on both trials. It receives no date, index or side information about the position. The protocol may differ for different d. Require certainty on the indicated copies. The grants used to ask questions on copies never enter the free trajectory.

A measurement giving opposite certain bits on two inputs restricts to zero and identity on their respective supports. Thus those supports are orthogonal. This conclusion is pairwise and does not require a single d that distinguishes all six. In particular the seven dates from i to $i+6$, $25\le i\le30$, have orthogonal samples at every separation of one to five receipts. The early menu permits the two ends to overlap.

## Six arbitrary gaps

Let $E_0$ bound H below, $E=\langle H-E_0\rangle<\infty$. Orthogonality rules out $E=0$. Measure each duration in units $\hbar/E$. With $X=(H-E_0)/E$ in the initial spectral probability measure, $X\ge0$ and $\langle X\rangle=1$. Autonomy gives

$$
 F(t)=\langle e^{itX}\rangle=0
$$

at every sum of one through five **consecutive** gaps within the six. For a mixed preparation take a purification with an idle reference. The total of the six dimensionless gaps is $ET/\hbar$.

Use three inequalities.

1. A run of k equal gaps l with $k\le5$ gives $F(l)=\cdots=F(kl)=0$, so $l\ge k\pi/(k+1)$ by the [equal-spacing proof](PERIOD.md#a-finite-word-fixes-three-minima).
2. Two different gaps l and h anywhere satisfy $l+h>16/3$ by the [two-zero proof](QUARTERS.md#two-distinct-zeros).
3. Two different **adjacent** gaps satisfy $l+h>2\pi$ by the extra zero at their sum, proved below. If $|h-l|/(h+l)\le0.3$ they satisfy $l+h>6.312$.

Let j count the occurrences of the shortest gap l.

| j | Lower bound on the total |
|---|---|
| 1, 2 or 3 | The other gaps are at least the next distinct length h. Thus the total is at least $3(l+h)>16$. |
| 4 | A run of two minima forces $l\ge2\pi/3$. Take one adjacent unequal pair across the boundary of a run of minima. Pair the other larger gap with another minimum. Two minima remain. The total exceeds $2\pi+16/3+4\pi/3$. |
| 5 | A run of three minima forces $l\ge3\pi/4$. Take an adjacent unequal pair l, h. For $r=(h-l)/(h+l)>0.3$, $l+h=2l/(1-r)>15\pi/7>6.312$. For $r\le0.3$ use inequality 3. The total exceeds $6.312+3\pi$. |
| 6 | Five equal gaps give $l\ge5\pi/6$, hence the total is at least $5\pi$. |

Since $3.14<\pi<3.142$, each unequal case costs strictly more than $5\pi+0.028$. At equality in the uniform case the [interpolation theorem](PERIOD.md#a-finite-word-fixes-three-minima) forces support on the six excitation energies $2\pi\hbar j/T$, $0\le j<6$, with no additional turns. The five vanishing moments are the nonconstant discrete Fourier coefficients of the six weights, so **each weight is exactly $1/6$**.

Conversely use exactly these six levels and their equal-amplitude superposition. Advancing by $T/6$ cycles the six orthogonal Fourier vectors. At each position a fixed d question reads the corresponding five-bit word d steps ahead, or waits d steps before reading the current word. These assignments work because the recorded responses repeat. Attainability covers **only the early menu on a fixed preparation**. The model returns to its initial ray after six steps, so a later question distinguishing those two ends would exclude it. See the [full-release comparison](../../openwave/anchor_test/full_opening/release/early/README.md).

## Three zeros from an unequal split

Let $0<l<h$ and $F(l)=F(h)=F(l+h)=0$. Put $r=(h-l)/(h+l)$. If $r>1/2$, the single-gap inequality gives $l+h=2l/(1-r)\ge\pi/(1-r)>2\pi$.

For $0<r\le1/2$ write $x=X(l+h)/2$, $y=rx$, $S(y)=\sin(y)/y$ with $S(0)=1$. Define

$$
 D(x,y)=x+(a\sin x+b\cos x)\cos y
 -(d\sin x+e\cos x)x S(y)+f\sin(2x)+g\cos(2x).
$$

The coefficients in each row are in **hundredths**. Choose one row for the fixed ratio r.

| r | $100a$ | $100b$ | $100d$ | $100e$ | $100f$ | $100g$ |
|---|---:|---:|---:|---:|---:|---:|
| $[0,0.2]$ | 317 | 272 | 48 | 79 | −9 | 46 |
| $[0.2,0.3]$ | 299 | 278 | 17 | 71 | 7 | 42 |
| $[0.3,0.5]$ | 260 | 281 | −23 | 64 | 6 | 36 |

In the spectral average all the trigonometric terms vanish. The products with $\cos y$ use the sums at $x+y$ and $x-y$. The products with $x S(y)=\sin y/r$ use their differences. The terms at $2x$ use the third zero. The certificate below gives $D>\pi$ throughout each indicated sector, and $D>3.156$ on the first two. Therefore $(l+h)/2=\langle D\rangle$ has the same bounds. Division by r requires different lengths. Small errors in the zeros can be magnified without bound near equal spacing.

### Exact certificate for the three sectors

The coefficient pairs $(a,b),(d,e),(f,g)$ have Euclidean norms at most $4.2,0.925,0.5$.

* For $x\ge20$ and $y\ge\pi/2$, use $|S(y)|\le2/\pi$. Then $D\ge x(1-1.85/\pi)-4.2-0.5>3.156$.
* For $x\ge51$ and $0\le y\le\pi/2$, use $1\ge S(y)\ge\cos y\ge0$ by averaging cosine. In each row $2x(ad+be)\ge a^2+b^2$. Expanding the square therefore gives $\|(a,b)\cos y-(d,e)xS(y)\|^2\le(d^2+e^2)x^2S(y)^2$. Thus $D\ge0.075x-0.5>3.156$.

On the rest, the [integer checker](six_gaps.py) uses the following grid.

* Take $x=0.030i$, $y=0.003j$. For $0\le i\le667$ take all j from 0 to $2i$, $2i$ to $3i$, or $3i$ to $5i$ in the respective sectors.
* For $667\le i\le1700$ it suffices to cover the rectangle $0\le j\le533$ in the first sector since $20.01>20$ and $1.599>\pi/2$.

Triangulate the strip between consecutive x columns within each sector. Connect the two bottom vertices, then advance by one grid step up one column at a time, drawing a triangle from each step to the current point in the other column. Advance the lower point first, advancing the other point if the lower column is finished. The bottom and top index differences are at most three in the first two sectors, five in the third. The coordinate widths of each triangle are thus bounded by 0.030 in x and 0.012 in y for the first two sectors, 0.018 in y for the third. In the rectangle the same construction works with equal bottom and top indices on the two columns.

Use $S(y)=\int_0^1\cos(ty)dt$, giving first and second derivative bounds $1/2$ and $1/3$. Product differentiation gives

$$
 |D_{xx}|\le4.2+53(0.925)+2<56,\quad
 |D_{xy}|\le4.2+52(0.925)/2<29,\quad
 |D_{yy}|\le4.2+51(0.925)/3<21.
$$

Write a point as a barycentric average of its triangle vertices. Taylor expansion there cancels the first derivatives. Coordinate variances are at most one quarter of the squared widths and the absolute mixed moment is bounded by Cauchy–Schwarz. Thus for y width b the linear interpolation error is at most

$$
 (56\cdot0.030^2+2\cdot29\cdot0.030\,b+21b^2)/8 .
$$

This is 0.009288 for $b=0.012$ and below 0.012 for $b=0.018$.

For sine and cosine use Taylor through degrees 219 and 220. For S integrate cosine through degree 218. Each remainder is smaller than $10^{-8}$ since $51^k/k!<10^{-8}$ for $k=219,220,221$. The checker evaluates exactly with common denominator $1000^{220}221!$ and rounds each function down to multiples of $10^{-8}$. Use the double-angle identities on the rounded sine and cosine. Each product error is less than $5\cdot10^{-8}$. Counting the factor x and both terms of the double-angle formulas gives total absolute coefficient sum less than 100, so the grid rounding and Taylor errors together cost less than $10^{-5}$.

The three minimum numerators over $10^{20}$ in table order are 316544317105406842620, 319426842295269233696 and 316084451996355907992. In the first two sectors $3.16544-0.009288-0.00001>3.156$. In the third $3.16-0.012-0.00001>\pi$.

## What a material clock would have to show

The six windows start at W receipts 25 through 30 and finish at receipts 31 through 36 respectively. The bound applies separately to each duration. Overlapping windows cannot be added as disjoint time. The smallest timing check compares two adjacent measured gaps in a window claimed to attain the minimum. Any inequality rejects that claim, assuming exact response probabilities.

Suppose independent measurements give rest mass m and identify the **whole predictor's** mean excitation E with $mc^2$ in its rest frame. For the proposed rest-frame de Broglie frequency $\nu=mc^2/(2\pi\hbar)$ this implies $\nu T\ge5/2$. One or two revolutions in six receipts are excluded under those identifications. If an integer number of revolutions is required it must be at least three. No particular higher frequency follows. Extra energy in the timing apparatus can break the identification of E with a single body's rest energy.

| Comparison | First physical premise to check |
|---|---|
| Repeat a fixed delayed question from two marked positions | The challenge uses the same instrument and no side information. The archived deterministic responses must correspond to certain readings on copies. |
| Price six positions of the free release | Include the full predictor in one autonomous evolution. Establish the marked dates on its own clock and measure the mean excitation relative to a physical lower bound. |
| Compare with a material frequency | Identify the body, measure its rest energy independently, and compare elapsed proper time and phase on the same marked events. |

A driven register with a six-entry counter can answer the same early questions. The signed books distinguish phases without supplying a physical duration, an excitation budget or a measurement of mass.

Run **python3 -IBS six_gaps.py** here to check both archives, the two-zero certificate, the three sectors and the action arithmetic. The replay uses the standard library.
