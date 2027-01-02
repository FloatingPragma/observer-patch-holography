# A sign decays while its square recovers

**2a · Level-indexed repair v0.1, mounted commands.** One observable predicts a factor of two decay on separate two-command histories. Its square rules out a nonnegative transfer on the same scale. A reversible random walk explains both. This comparison uses the [four command openings](../../../../../openRSI/commands/RUN.md), separate from the [96 passive releases](PASSIVE_CURRENT.md).

## Two readings of one record

Use [C's local comparison with V](../../../../../openRSI/commands/MARKS.md). On the bounded Level 202 panels C is 65183, B is 65176, V is 65166 and U is 65180. On the complete Level 5 sphere they are 2039, 2036, 1998 and 2034 respectively. At C's receipt $k$ from B, set $x=1$ if C has already paid B at least $k$ times. Let $m$ be the latest delivered V credit and $y=3k-2-x_2-m$, retaining the first value of $x$ at $k=2$. Both are bits. Read successive points at $k=2,3,4$. After the commands end, U independently checks the final pair by whether C paid in its next P and S intakes, giving $1-x,1-y$.

Take the two commands **J and G** with the [same two caps](../../../../../openRSI/commands/MIX.md) and different reply rules. Give the four openings equal weight. At each step weight the two instructions equally and independently. The laboratory supplies the permissions and these weights. Compare the sign $X=(1-2x)y$ and the square $X^2=y$. The square is the bit that needs the delivered clock mark.

| Mean product | Lag 0 | Lag 1 | Single decay forecast for lag 2 | Measured lag 2 |
|---|---:|---:|---:|---:|
| Sign | 1/2 | 1/4 | 1/8 | 1/8 |
| Square | 1/2 | 1/4 | 1/8 | **3/8** |

Fit the first two columns on one-command records only. Predict $C_2=C_1^2/C_0$ for a single exponential. Compare to separate JJ, JG, GJ and GG records. This is a retrospective split. Every measured triple also agrees with composing the one-step tables. Both adjacent pair distributions agree, and reversing the triples preserves their weights. On each of six panels the four openings and four command pairs give 16 paths. The two priorities and two bounded placements repeat the design. Replacing J by free F and using $(1-2x)(1-y)$ gives the same table.

Both Hankel determinants $C_0C_2-C_1^2$ pass, with values 0 and 1/8. But a nonnegative self-adjoint contraction requires $C_2\le C_1$. The square misses by **1/8**, also after subtracting its mean. In the measured J,G table the two commands exchange adjacent points on the path $01,10,11$ and leave $00$ alone. The endpoint sign decays by half because one command moves an endpoint to the centre while the other leaves it alone. This finite walk accounts for the observations without a wave or an energy calibration.

## What if C keeps every other reading?

The measured **two-command** transfer is positive. For each of the three connected starting points, two of four paths return and one reaches each other connected point. The isolated point stays fixed. On the connected part this is $I/4+3\Pi/4$, where $\Pi$ averages all three values. The constant mode is unchanged and both contrasts shrink by a factor of four. This is also the diffusion step $\exp[-(\log 4)(I-\Pi)]$. The square has values 1, 0, 1 on the connected points and 0 on the isolated one. Its mean product is $1/3+(1/6)(1/4)^n$ after $n$ such steps if the same transition repeats with independent choices. This predicts $11/32$ after four commands. In the [subsequent four-command test](COMMAND_FOUR.md) on one bounded Level 202 placement, C measures exactly $22/64$.

Thus a diffusion description at the longer spacing fits the endpoints and loses a real distinction. At the first intermediate receipt a positive square root of that transfer would predict $5/12$ for the mean product of the squares instead of the observed $1/4$.

## Can reweighting restore positivity?

For the four uniformly prepared inputs use signs $a=(-1)^x$, $b=(-1)^y$ and $ab$. The [checker](command_transfer.py) measures these transformations for all five single commands.

| Command | Next $a$ | Next $b$ | Next $ab$ |
|---|---|---|---|
| F | $-b$ | $-a$ | $ab$ |
| J | $b$ | $a$ | $ab$ |
| G | $a$ | $ab$ | $b$ |
| T | $-b$ | $a$ | $-ab$ |
| L | $b$ | $-a$ | $-ab$ |

For any preparation-independent probabilities $f,j,g,t,l$ in that order, the one-step products between $b,ab$ give

$$
\begin{pmatrix}0&g\\g&f+j-t-l\end{pmatrix}.
$$

The determinant is $-g^2$. Any positive weight on G fails link reflection positivity. Either balanced pair above gives determinant $-1/4$. This obstruction also holds for a larger nonnegative transfer with the same two observables.

The full four-state transfer is a nonnegative self-adjoint contraction exactly for $g=0$, $f=j$, $t=l$ and $f\ge t$. Indeed both $a,b$ then require zero off-diagonal coupling because both diagonal entries vanish at $g=0$. The table gives those two equalities. The remaining parity eigenvalue is $2(f-t)$. Any decay inferred that way depends on the chosen command probabilities. These tests concern ordinary scalar observables at one command spacing. They assign no rest energy to a free excitation.

Run `python3 -IBS command_transfer.py` here. It checks [orders](../../../../../openRSI/commands/orders.json.gz), [additional commands](../../../../../openRSI/commands/mix.json.gz) and [clock marks](../../../../../openRSI/commands/marks.json.gz).
