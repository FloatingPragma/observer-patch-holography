# When does a settled opening give a steady local clock?

[Plan](PHASE_PLAN.md) · [Opening constraints](frame.py) · [Phase reader](phase.py) · [Full releases](phase_trial.py) · [Tests](test_phase.py) · [Ratio](phase.json) · [Pairs](../hinge_pairs/phase.json)

**Two calibration readings suffice in 48 preparations on the smallest sphere.** Every home can then identify a delivery from just three words of that delivery. The same preparation condition fails on the next two spheres. The phase measures intervals in groups of arrivals. Its relation to independent proper time remains open. Hinge Ratio and Hinge Pairs agree throughout this steady sector. The final law remains open.

## 1 · Work backwards from constant strength

Require the square at every home to stay at launch strength. This keeps the [Ratio weight](README.md) at one. Use an unedited opening, with all votes positive, so each corner launches five equal words of value $q=2$. Write $b_{ij}$ for the sign of the first word received by $i$ from $j$. Fill the rest of matrix $B$ with zeros. Then $B^T=-B$. Let $a=B\mathbf1$.

At delivery one every square is still at launch strength. The next send on the lane to $j$ is $q(2a_i/5-b_{ij})$ before routing. In units of $q^2/25$ the three sent squares per corner are

* $1,1,1$ if the three signs agree,
* $9,9,49$ in some order if one sign differs.

For strength to stay constant, each home must receive the sum it sent. A home sending three ones needs all three neighbours to send ones. Connectivity would force unanimous signs at every home, alternating along every contact. A five-sided ring forbids this. Thus every $|a_i|=1$. The sum 67 requires exactly one incoming 49. Equivalently exactly one of the three $b_{ij}a_j$ is positive. Hence

$$
B^2\mathbf1=-\mathbf1.
$$

Conversely this equation gives $\sum_i a_i^2=N$ by skew symmetry. The $a_i$ are odd, so every magnitude is one. The condition fixes the second balance. The following calculation shows it fixes every later one.

## The exact phase

First use the fixed rule. Put $\sin\theta=1/5$ with $0<\theta<\pi/2$ and $c=\cos\theta$. Write $m_t$ for the mean over the five lanes at a corner. All corners within a home agree by the uniform launch and the common turn. Signed routing twice gives minus the input. Eliminating the preceding return gives $m_{t+2}=m_t+2Bm_{t+1}/5$ with $m_0=q\mathbf1$ and $m_1=qa/5$. Even means are $q\cos(t\theta)\mathbf1$ and odd means are $q\sin(t\theta)a$.

Set $d_{ij}=b_{ij}a_j$. The external words are

$$
x_{ij,t}=\frac q c
\begin{cases}
\cos((t-1)\theta)+ d_{ij}\sin(t\theta) & t\text{ even},\\
b_{ij}\cos(t\theta)+a_i\sin((t-1)\theta) & t\text{ odd}.
\end{cases}
$$

Substitution gives $x_{ij,t+1}=b_{ij}(2m_{j,t}-x_{ji,t})$ and the launch. The incoming squared sums agree across homes at every delivery since $\sum_j d_{ij}=-1$ and $\sum_j b_{ij}=a_i$. The same holds for outgoing sums by replacing $x$ with $2m-x$. Routing preserves their aggregate. Thus the incoming and outgoing totals balance at every home at each transfer. By induction the Ratio weights remain one, so this is also the exact nonlinear execution.

## 2a · One home, one later triple

Read $b$ and $d$ from $x_1/2$ and $5(x_2-2)/4$ at any one corner. Each triple then obeys $x_{t+4}+x_t=46x_{t+2}/25$. Only the first two calibrated triples and the fixed band formula enter the [reader](phase.py).

Since $2\cos(2\theta)=46/25$ is rational and nonintegral, $\theta/\pi$ is irrational. Otherwise the sum of a root of unity and its inverse would be an algebraic integer. Within either parity, proportionality at distinct positions $t,u$ would require $c\sin((t-u)\theta)=0$ by the two coefficient determinant. For opposite parities the slot with the lone value must agree. Then $b=-a_i d$ and the determinant up to sign is $c\cos((t-u)\theta)$, also nonzero. Thus each line identifies one positive integer position at exact precision. No clock label is needed on that report.

At positions 1 through 32 the minimum squared sine between two different lines exceeds 0.004. This uses all 496 pairs per home, including lines differing in parity. The distance between their orthogonal projectors in operator norm is the sine. A measured line within 0.03 of its true projector therefore selects it uniquely in this window. This bound does not extend to an unlimited clock.

## 1 and 2b · Which spheres admit it?

From the pilot recover a settled frame by reading the first incoming signs. Changing home frames by signs $v$ gives $D B D$ with $D=\operatorname{diag}(v)$. Solve $(B^2+I)v=0$ exactly. Require every entry to be a sign. Fix the global ambiguity by taking the first entry positive. This covers all settled signs on a sphere. The ratio of any two solutions has product one on every corner ring. Since the rings generate the cycles, transporting that ratio from one chosen home gives a well-defined frame.

| Level | Seed | Root | Kernel dimension | Admissible frames |
| --- | ---: | ---: | ---: | ---: |
| 0 | 14130324 | 7 | 12 | 48 |
| 1 | 14130325 | 0 | 0 | 0 |
| 2 | 14130326 | 12 | 0 | 0 |

An independent sum of the directed squares over all 524,288 Level 0 frames gives the same 48. Take the first admissible frame in lexicographic order with positive signs first. Switch homes 9, 11, 13, 15 and 19 in the pilot’s settled signs before repair. The [Ratio](phase.json) and [Pairs](../hinge_pairs/phase.json) receipts include SHA-256 digests of the pilot and each test. Normalize the Pairs reports by $315^t$. Each of the twenty homes identifies each of thirty later positions in reverse presentation order with varying positive gain. They agree on all 600 positions per law.

**One switched home.** Also switch home zero. At groups one through four, 4, 7, 16 and 19 homes respectively change a reading from the prepared run. The [boundary balance](PROBE.md) departs from launch strength at 0, 8, 16 and 19 homes. Both laws give these counts. The first changes already affect calibration. The unperturbed result neither separates the laws nor establishes an autonomous material clock on an arbitrary opening. The shared ordered events still admit different assignments of elapsed time.

~~~sh
python -B -m model.candidate_laws.hinge_ratio.phase_trial
python -B -m model.candidate_laws.hinge_ratio.phase_trial --control
python -B -m pytest -q model/candidate_laws/hinge_ratio/test_phase.py
~~~
