# Two neighbouring currents on free release

**2a · OW-03 and OW-30 · Retrospective.** At U, the ordered correlation of
two collective readings distinguishes forward from reversed records. The
first four lags predict a return through intake **17 on complete Level 5**
and **31 on bounded Level 202**. Every launch breaks that prediction
within two more marks. No nonconstant function of the two signed
currents at one mark admits a stationary positive Euclidean transfer even in
the successful window.

## The comparison

Run `python3 -IBS read.py` here. Use the [free books](../../../../../../../../../independent_time/README.md)
without a grant or purchase after release. Compare all 64 launches equally
on each mounting. The two scans give identical signed pairs through 35
intakes and count once. Use U's completed intake number and the
[one-loop rule](../README.md) on the same past within 52 books. Count
newly included issues forward minus backward, closing each loop at U.

| U | A | B |
|---|---|---|
| 65180 | U → 65183 → 65176 → 65155 → 65158 → 65157 → U | U → 65171 → 65174 → 65173 → 65178 → 65183 → U |
| 2034 | U → 2039 → 2036 → 2043 → 2046 → 2045 → U | U → 1941 → 1942 → 1937 → 2032 → 2039 → U |

The shared edge cancels in $A+B$, leaving the ten-edge perimeter. It
counts twice in $A-B$. Let $X=(S,D)=((A+B)^2,(A-B)^2)$.

**Stationarity depends on preparation.** At intakes 4 and 5 the sums of
$X$ across launches change from $(48,272)$ to $(64,512)$. Give the four
origins 4–7 equal weight per launch. For these 256 votes *every joint
distribution* of consecutive signed pairs agrees under translation
within the window ending at 17 or 31. Pages never wrap. Starting one
intake earlier, 32 launches already disagree between marks 3 and 7.

## A prediction and its limit

Use only lags 0–3, through intake 10. For either signed current $J$,
write $c_k=E[J_t J_{t+k}]$. The translated products give

$$
E[(J_t+J_{t+1}+J_{t+2}+J_{t+3})^2]
=4c_0+6c_1+4c_2+2c_3=0.
$$

In any stationary continuation each four-mark sum vanishes. Subtract
consecutive sums to predict $J_{t+4}=J_t$ on every launch. All 64 match
at the withheld marks 11–17 or 11–31. Then 32 first miss at 18 or 32 and
the rest at 19 or 33. At the first excluded pooled lag, totals of $X$
change from $(224,1568)$ to $(276,1532)$.

Write $K_k=64\,E[(X_t-\mu)(X_{t+k}-\mu)^T]$, with $\mu=(7,49)/8$.

| Lag | SS | SD | DS | DD |
|---:|---:|---:|---:|---:|
| 0 |55|−15|−15|1159|
| 1 |9|19|−5|−127|
| 2 |−21|61|61|619|
| 3 |9|−5|19|−127|

Reversing the four-mark records preserves both autocorrelations but
exchanges 19 and −5. The four Fourier matrices are positive semidefinite.
A real-time rotation with constant, half-turn and quarter-turn components
fits, as does a classical cycle. Neither establishes spatial propagation.
For a self-adjoint transfer the mixed entries must agree. S also fails
the reflection determinant $55(-21)-9^2\ge0$, and D fails lag-one positivity.

## Can another detector rescue positive transfer?

For any centred, variance-one real $f(A,B)$ write $C_k=E[f_t f_{t+k}]$.
Count transitions $W_{ij}$ between the 11 signed pairs in one mark and
let $d_i$ be the equal row and column counts. Then $C_1$ is the quadratic
form of $P_{ij}=(W_{ij}+W_{ji})/(2d_i)$ with weights $d_i/256$. This
needs no Markov assumption. Eleven exact power traces give the
characteristic polynomial of $8P$,

$$x^3(x^2-64)(x^2-32)(x^2-8)(x^2-4).$$

The constant eigenvector is simple, so $C_1\le1/\sqrt2$ while $C_4=1$.
A positive self-adjoint contraction, including stationary reversible
diffusion sampled at equal steps, requires $C_1\ge C_4$. Its maximum
error on these two normalized products is at least
$(1-1/\sqrt2)/2$. Even without contractivity, $C_0=C_4=C_8=1$ forces
$\|(T^4-I)f\|^2=0$, leaving only eigenvalue 1 for positive $T$.

**A surviving label.** Allowing also eigenvalue −1 requires $f_{t+2}=f_t$.
For functions of $X$ alone, joining values two marks apart gives exactly
two classes, $D\le1$ and $D>1$. Up to scaling and offset the sole
nonconstant survivor is $L=1_{D\le1}$, with centred products
$(1+2(-1)^k)/16$. Two marks together remove the oscillation.
$L_t+L_{t+1}$ is 1 precisely for a single middle launch (`f` or `o`),
and 0 for blank or double, a 32–32 split. This static label admits the
identity transfer. The first window crossing the cutoff misses 14 of 64.

The tests use mark shifts. Equal elapsed intervals, a physical frequency,
and a relation to energy require independent measurements. The exclusion
concerns this observable domain, origin mixture and transfer hypothesis.
