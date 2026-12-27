# Can the same ordered interpretation survive a fourth moment?

**It fails on all 120 contacts of the eighty-home chart for both new preparations.** Each comparison uses just two consecutive differences between neighbouring ring readings. The original unfiltered launch passes this necessary test, with much more noise. Matching the quiet power more closely has made this test harder to pass.

Janus Interval is an experiment on the Janus service. The final law is open. This is an exact consequence of the sign probabilities and the specified reader. It is an additional audit of the [one-exchange](PRIME.md) and [two-exchange](TWICE.md) results. No test seed was reserved for estimating a fourth moment. The result excludes a specific extension of the two-point description. It leaves other instruments and limits open.

[Exact calculation](fourth.py) · [Checks against local books and operator products](test_fourth.py)

## 2b · The comparison two homes can make

Homes 0 and 3 both have the readings for the two hexagons containing their common contact. Take the difference between rings 1 and 2 at the first two available comparisons on a free launch. Use receipts four and six for the original rule, six and eight after one exchange, eight and ten after two. The [first signed source](prepare.py) at home 0 in slot zero changes the outgoing reports towards these two rings by $+2$ and $-2$ for the positive mark. The immediate change in the next difference is $2/d_i+2/d_j$, where $d_i,d_j$ are the ring sizes.

The proposed magnitude of the imaginary entry is one quarter of that change,

$$
a=\tfrac12(1/d_i+1/d_j).
$$

It is $1/6$ in this example. The local rule gives the same formula for every adjacent pair. The active tests cover a spanning set of 41 dipoles per onset. The calculation on all 120 uses the proved linear response. No experiment independently establishes the factor one quarter as a physical constant.

## 2a · What the interpretation would require

Let the two differences be $X,Y$. Ask for a positive operator description with two extra properties.

1. Their commutator is a scalar with magnitude $2a$, so it is fixed also inside higher products.
2. The moments through degree four of every real linear combination of the two operators agree with the same linear combination of the two records. Equivalently the fully symmetrized products through degree four have those record moments.

The [two-point test](ORDER.md) alone implies neither property. No joint sharp measurement of noncommuting operators is assumed.

Write $V$ for the covariance, with both means zero, and

$$
R=\sqrt{\det V}/a .
$$

Here $R$ refers to a local pair, which can mix modes. Positivity at second order requires $R\ge1$. Whiten the pair by $V^{-1/2}$ and multiply by $\sqrt{R/2}$. Choose the sign of one row so the new operators obey $[Q,P]=i$. This works because the determinant of the real change of coordinates has magnitude $1/(2a)$. Each variance is $R/2$ and the symmetric cross moment vanishes.

Set $A=(Q+iP)/\sqrt2$ and $N=A^\dagger A$. Positivity requires $\langle(A^2)^\dagger A^2\rangle=\langle N(N-1)\rangle\ge0$. Since $2N=Q^2+P^2-1$ and $Q^2P^2+P^2Q^2$ equals twice the fully symmetrized product minus one, the required value is

$$
\frac14\left(\mathbb E[(q^2+p^2)^2]-4\mathbb E[q^2+p^2]+2\right).
$$

Lower case denotes the transformed numerical records. This calculation is sensitive to operator order. Directly multiplying the recorded numbers in the unsymmetrized expression for $N(N-1)$ would give the wrong constant.

### Evaluate the fourth moment without fitting a histogram

Both differences are linear functions of the [independent sign triples](PRIME.md) under the ideal draws. Write the coefficient columns as $l_j$, so $V=\sum_j l_j l_j^T$. Put

$$
h_j=l_j^TV^{-1}l_j,\qquad Z=\tfrac14\sum_j h_j^2.
$$

The diagonal entries $h_j$ of the projection onto the two rows sum to two. A fair sign has fourth cumulant $-2$. In the transformed pair the squared length of column $j$ is $Rh_j/2$. Expanding the independent signs gives the three Gaussian pairings minus twice the sum of fourth powers of these lengths. Thus the mean squared radius is $R$ and its second moment is $2R^2(1-Z)$. The necessary inequality becomes

$$
\boxed{\quad \langle(A^2)^\dagger A^2\rangle
=\frac{(R-1)^2-ZR^2}{2}\ \ge\ 0 . \quad}
$$

The [calculation](fourth.py) uses integers for the two rows with a single denominator. It evaluates $R^2,Z$ as fractions and checks $(1+R^2(1-Z))^2\ge4R^2$. Both sides before squaring are nonnegative. Rounding affects only the display.

| Preparation | Sizes | Contacts | $R$ | $Z$ | Required value |
| --- | --- | ---: | ---: | ---: | ---: |
| Original | 5 and 6 | 60 | 1.966664 | 0.044454 | 0.381251 |
| Original | 6 and 6 | 60 | 1.972027 | 0.038675 | 0.397216 |
| One exchange | 5 and 6 | 60 | 1.129588 | 0.020272 | −0.004537 |
| One exchange | 6 and 6 | 60 | 1.140620 | 0.016910 | −0.001113 |
| Two exchanges | 5 and 6 | 60 | 1.077950 | 0.021024 | −0.009177 |
| Two exchanges | 6 and 6 | 60 | 1.086372 | 0.018362 | −0.007106 |

The tests also replay the first passive seed in each group and compare the rows with both consecutive measurements at every home. The [independent checks](test_fourth.py) expand an oscillator product on levels away from a finite cutoff and enumerate every sign vector of a separate nonspherical example. The 120 comparisons overlap. Their count is the domain of the calculation, with no sampling error assigned to the exact sign law.

## 1 · What this demands of a preparation

If $m$ independent signs contribute, Cauchy–Schwarz gives $Z\ge1/m$. At relative excess $R-1=\epsilon>0$ the two rows therefore need at least $(1+\epsilon)^2/\epsilon^2$ contributing signs. Merely adding unused signs cannot help. In particular, as the power approaches the quiet value, the largest squared column weights must shrink.

As a control, sum independent copies of both readings and divide by the square root of the number of copies. At unchanged proposed gain this keeps $V$ fixed and divides $Z$ by the copy count. Two copies would suffice for this inequality on both contact types after one exchange. After two exchanges the required counts are five and three respectively. These are arithmetic comparisons. They require a new preparation and a compatible source. No such controller was executed. Passing one inequality would leave other fourth moments untested.

### Why exact agreement at every order would still fail

At any fixed finite sign budget $X$ has finite support. Suppose all its moments agree with those of an operator with a nonzero scalar commutator with $Y$ on a common polynomial domain. For distinct support values $x_i$, put $p(x)=\prod_i(x-x_i)$. Lagrange interpolation gives a polynomial $b$ with $b(x_i)=1/p'(x_i)$. Then $f=bp$ vanishes on the support and has derivative one there. Consequently $\langle f(X)^2\rangle=0$. Cauchy–Schwarz forces the expected commutator of $f(X)$ with $Y$ to vanish, whereas the scalar commutator rule gives $\langle f'(X)\rangle[X,Y]=[X,Y]$. This contradiction concerns exact moments at finite size. It does not rule out a controlled limit, a noncentral commutator or a different relation between the observed combinations and operator measurements.

## Replay

~~~sh
python -B -m model.candidate_laws.janus_interval.ring.fourth
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_interval/ring/test_fourth.py
~~~
