# What does a reciprocal survey predict for 7?

**2a and 2b · Level 2.** Take [any weights on these 36 openings](README.md).
Keep the fraction funded by 33 at $w=21/36$, the last-door histogram
$X$ at 0 and the fraction $Y=2$ at 7 at their reference values.
If both directions read one inner product and its two-spoke determinant
reads the joint bond frequency, **7 must hit door 0 on 10/36 of probes**.
This does not even require fixing the triple frequency.

## Proof on the recorded support

Condition on funding at 33. Every other buyer leaves $X=0$, so the
conditional row totals are $r=(3,2,2)/7$. Let $a,z$ denote the conditional
frequencies of $(0,2),(2,2)$. No opening gives $(1,2)$. The probe fraction
across all funders is $q=\Pr(Y=2)-wz$.

For each of the 21 openings funded by 33 the [census](check.py) verifies
the following signed indicators on spokes 7 and 33. Averaging gives $J$.

$$
\begin{pmatrix}[X=1]+[Y=2] &[X=0,Y\ne2]\\
[X=1]&[X=0]\end{pmatrix}
\quad\Longrightarrow\quad
J=\begin{pmatrix}r_1+a+z&r_0-a\\r_1&r_0\end{pmatrix}.
$$

Both bonds occur precisely at $(0,2)$. The reciprocity and minor errors
are $e=J_{12}-J_{21}=r_0-r_1-a$ and $m=\det J-a=r_0z-r_2a$.
Eliminate $a$ and use $z_*=2/21$ at balance.

$$
m-r_2e=r_0(z-z_*)=-\frac{r_0}{w}\Delta q,
\qquad \max(|e|,|m|)\ge\frac47|\Delta q|.
$$

For the pair histogram $p$ across **all** funders the
[finite first law](../modular_cost/RecordedFirstLaw.lean) therefore gives

$$
\Delta H=\log(10/7)\frac{w}{r_0}(m-r_2e)-D(p\Vert p_*).
$$

When both tests pass the linear term vanishes. Joint entropy then falls
strictly for every different pair histogram. If the full $Y$ marginal
also stays fixed the loss equals the gain in mutual information.

## Sharpness on paid tickets

Start with two trials per key in the [fixed bank](../../../fixed-books.json.gz).
Specify opening keys by their predicted closing words and read the next
payment separately. These retrospective selections reuse earlier records.

* With 33 funding, move two counts from 2001 to 2201, one from 2002
  to 2202 and one from 0001 to 0201. With 0 funding move two from
  0201 to 0001 and two from 0202 to 0002. The probe drops from 20 to
  17 hits in 72. The errors are $-1/42,+1/42$, attaining the bound.
* Instead, with 33 funding move one count from 0101 to 0001 and one
  from 2001 to 2101. All signed entries and bond frequencies agree.
  The probe stays at 20 hits. Joint entropy falls.

Run **python3 -IBS rigidity.py** here. The [reader](rigidity.py) checks
both marginals, the bound and the strict loss. This result restricts
one signed interpretation. Whether the law selects these weights and
whether these readings measure proper area or stress remain open.
