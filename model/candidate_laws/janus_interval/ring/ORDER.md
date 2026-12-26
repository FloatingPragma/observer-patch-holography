# Can the measured response supply the missing operator order?

**The compensated experiment fails this test at every nonzero gain.** The one-kick control survives a more limited test. Its first source column admits a positive two-point description on both measured charts. That description predicts a different later coupling and fails at a fixed proposed gain on finer charts.

This is a further audit of the [source records](SOURCE.md) of Janus Interval. Janus is the reference candidate and the final law is open. The question concerns the same observed field, its symmetric moments and one specific identification of its change under a source with a commutator. It does not exclude other measurements or a description of a controller acting at several times.

The [later experiment](PRIME.md) changes the preparation and tests fresh kicks. The [variance bound](BOUND.md) applies even when the preparation is nonlinear.

## 1 · Substrate

Denote the neighbouring average by $P=D^{-1}J$. For each ring, $x_1,x_2,\ldots$ are the successive incoming means. The first four comparisons in the [split memory](MEMORY.md) give $y_1=x_1$, $y_2=x_2$, $y_3=x_3+x_1/2$ and $y_4=x_4+x_2/2$. Consider the reading

$$
Z=y_4-2Py_3+y_2/2+Py_1=x_4-2Px_3+x_2.
$$

Neighbouring rings can compare these numbers at receipt ten. Without intervention the last expression vanishes by the wave equation. A kick between comparisons one and two leaves it zero too. Withdrawing the first return between three and four instead gives $DZ=-d$ exactly, where $d$ is the signed dipole in the [source test](SOURCE.md). The [local check](memory.py) tests the zero on all 48 passive launches. The [source check](source.py) finds exactly two nonzero components in each of 240 compensated releases and none in 80 single releases. These are checks on the same books, with no added samples.

## 2a · Observer measurements and effective fields

For any positive description with the observed symmetric moments, the free $Z$ has zero variance and zero mean. Cauchy–Schwarz then gives $\langle ZB\rangle=\langle BZ\rangle=0$ for every finite-variance observable $B$. Therefore an expected commutator with one first source must vanish on this combination. The measured compensated response violates this necessary condition. It includes a real second intervention. Even perfect agreement with the sine of the mode angle would not justify dropping that intervention from the interpretation.

This obstruction applies to the proposed linear identification, including any nonzero common scale. It does not turn a finite kick automatically into a differential response. Linearity of the balance and memory before angular detection gives the response coefficient in this experiment. The nonlinear sign detector alone would be insufficient.

### What the single kick permits

Use one nonconstant area-normalized mode of $P$ with eigenvalue $\beta$. Keep the two incoming readings as coordinates. In these units their free symmetric covariance has diagonal $1/6$ and off-diagonal $\beta/6$. Write the possible ordered moment matrix as

$$
C=\frac16\begin{pmatrix}1&\beta\\\beta&1\end{pmatrix}
  + i a\begin{pmatrix}0&-1\\1&0\end{pmatrix}.
$$

Let $X$ have the first two coordinate vectors as rows one and two. Obtain later rows by the recurrence $X_{t+1}=2\beta X_t-X_{t-1}$. Let $H$ be the lower triangular split memory on the recorded interval. Then $Y=HX$ and the free symmetric moments are $Y\operatorname{Re}(C)Y^T$. All null vectors of these symmetric moments must also be null vectors of the ordered moments by positivity. Thus the ordered completion within this mode must be $YCY^T$. Conversely every positive $C$ gives such a completion. This is a second moment statement only.

The first imaginary column divided by $a$ is the response to a single kick normalized to unit initial change. It is the sine response followed by the same memory as the observations. Positive semidefiniteness requires

$$
|a|\le\sqrt{1-\beta^2}/6 .
$$

At the proposed quarter-response normalization the unit dipole contributes $1/3$ at lag one, so $a=1/12$. The [exact checks](test_order.py) show $3-4\beta^2>0$ for all nonconstant modes on both charts. They use a rational congruence of $3I-4B^2$ for $B=D^{-1/2}JD^{-1/2}$, replacing only the constant direction's eigenvalue by one. This establishes positivity for the single initial column in a mode-by-mode completion. It supplies neither the gain nor a quantum instrument.

## 2b · Shared predictions

Two later impulses distinguish that completion from a time-independent local coupling. In units of the first imaginary entry, the entries for $(3,2)$ and $(4,3)$ would have to be $1/2$ and $1/4+2\beta^2$. Multiplying $Y$ by the antisymmetric part of $C$ gives both numbers. A fresh copy of the same instantaneous kick always gives one at the next comparison. The former prediction therefore requires a change in gain and the latter a spatial operation involving the two-step average. Those are predictions for independent later interventions. The withdrawal tied to the first mark is not an independent later source.

### A bound before spending more on larger spheres

Consider the same area convention on a regular subdivision with $K$ pieces per original edge. This is a graph calculation. No larger settlement is claimed. On the five original triangles about one old corner take height $K-r$ on the $r$th row and zero outside. Subtract the same function at the antipodal corner. For $K\ge2$ the two hats have no common or adjacent positive-height sites. The difference has zero area mean. Each half has $5r$ sites in row $r>0$ before the boundary and $5(2r+1)$ edges between rows $r$ and $r+1$. Its degree-weighted squared norm and sum of squared edge differences are

$$
5K^2+30\sum_{r=1}^{K-1}r(K-r)^2=\tfrac52 K^2(K^2+1),
\qquad \sum_{r=0}^{K-1}5(2r+1)=5K^2 .
$$

The largest nonconstant $\beta$ is at least $1-2/(K^2+1)$ by the Rayleigh quotient. Hence a common gain must satisfy $|a|\le K/[3(K^2+1)]$. Already at $K=4$ the bound is $4/51<1/12$. Any fixed nonzero gain fails eventually if the same free startup readings are used. A proposed repair has to address the preparation, the time at which the detector begins to read, or the relation between the source and the measured quantity. Extending only the end of the history leaves this early test unchanged.
