# Can a choice of when to ask conceal extra transfers?

**Yes for the two [reduced readings](ELAPSED.md). The fuller delivered header identifies the mean count even under that choice.** The extra reading uses the signed history already sent by the service. It requires neither a page number nor a second clock.

[Plan](STOP_PLAN.md) · [Reader](stopping.py) · [Counts](stopping.json) · [Checks](test_elapsed.py)

Experimental routed variant of alternating Janus Balance. Janus is the reference candidate and the final law is unknown. This OPH-09 comparison reuses the 192 releases after the reduced test. It gives no independent replication of that test.

## 1 · A predictable change of appointment

Keep a sharp source $p$ and number the following transfers starting at one. Ordinarily read the fourth. Sometimes wait until the sixth instead. Choose before the fourth question is drawn. Apply the probabilities as weights on each trajectory. The service and the tickets are unchanged.

If the second transfer is weak, never wait. Otherwise call its signed sharp direction $q$ and put $x=u_q\cdot L u_p$, with $L$ the forward linear part of the [weak update](law.py). The chance of waiting is

$$
w=\frac{1-|x|}{1+x}
\begin{cases}
1 & \text{if the fourth request will be weak},\\
1/2 & \text{if it will be sharp}.
\end{cases}
$$

The first sign on the third report supplies that flag. All 144 pairs satisfy $|x|<1$.

Conditional on $p$, the first transfer is weak. Its product is independent of the pulse choosing the second type. Averaging over that product gives $L u_p$. Hence the second transfer is sharp with probability $1/2$ and then has signed direction $q$ with probability $(1+x)/12$. The first factor in $w$ leaves equal mass on opposite $q$. The selected response therefore has zero mean at the third request, which is weak. Averaging over that weak product preserves zero mean.

The last factor in $w$ selects a mixture of two thirds weak and one third sharp at four, each with zero mean input. The [type transition](ROUTED.md) preserves these proportions and both zero means. At six the orientation is the same. A fresh question and product depend on the response only through an affine probability. Thus the **whole reduced terminal distribution** on this subensemble is the same at four and six for every $p$. This includes the question port. The other trajectories have identical appointments by construction.

With $x_{ab}=u_b\cdot L u_a$, the initial opening on 1 gives signed source probabilities $(1+x_{1p})/12$. The unconditional waiting probability among eligible sources is

$$
P = \sum_{p,q}\frac{(1+x_{1p})(1-|x_{pq}|)}{384}
=\frac{345-37\sqrt5}{1200}.
$$

## 2a · A reading with known drift

Read the request type, starting port $a$ and signed excess $k$ from the current packet. Call this header $H$. The [sign law](law.py) gives the mean weak product $x_k$ from $x_0=M\cdot u_a$ and

$$
x_{k+i}=\frac{x_k+i d}{1+i x_k},\qquad
P(i\mid a,k)=\frac{1+i x_k}{2},\qquad i=\pm1,\quad d=M\cdot M.
$$

Both orientations obey this recursion. For a sharp request put $f(H)=-1$. For a weak request at $a$ put $f_0=0$ and $f_{-1}=f_1=3$. Compute the rest outwards from

$$
\sum_i P(i\mid a,k) f_{k+i}=2 f_k+3.
$$

The equation holds at zero. Each step outwards has positive probability since $|x_k|\le\sqrt d<1$. A weak request is followed with equal probabilities by a sharp request or a weak request at the updated excess. Its next expected reading is $-1/2+(2 f_k+3)/2=f_k+1$. A sharp request always leads to a weak request at zero, also a gain of one.

Let $T$ be a bounded appointment made from earlier reports, before drawing the fresh question and signs at $T$. Stay within the available transfers and header capacity. The first header reads zero. In the sum of the increments from one to $T$, the event of continuing past $h$ is known before drawing the answers at $h$. Each included increment then has conditional mean one. Thus

$$
E[1+f(H_T)]=E[T].
$$

Any two such choices with identical full header distributions have the same mean count. A change that only postpones appointments, with positive probability of an actual delay, must change the header distribution. This implication uses the ideal independent tickets. The value in one trial can be far from its count. The argument does not identify a general distribution of counts or a physical duration.

## 2b · Shared readings and uncertainty

On each matched route the sender and receiver share each word used. The comparison uses those pairs' reports and the external route match, as in the [original experiment](ELAPSED.md). It does not assume a single home knows the whole route. A later question, reply or ticket is unavailable to the selector.

| Reading | Prediction | Observed | Simultaneous 95 percent radius |
| --- | ---: | ---: | ---: |
| Delay probability | .21855 | .22221 | .01076 |
| Change in intensity | 0 | −.00104 | .04303 |
| Change in type score | 0 | .00254 | .06455 |
| Header at four | 3 | 3.05708 | .52757 |
| Change in header | .43711 | .43805 | .28347 |

Here the header column measures $f$. Among the 22,894 trajectories the change has a positive lower bound. The [receipt](stopping.json) stores sums in order of weight, early reading, weighted change, then changes in the weak and sharp intensity numerators and type score. Each triple $(a,b,c)$ denotes $(a+b\sqrt5)/c$. Divide the sharp numerator by $\lambda$ from the [first test](ELAPSED.md). Each bin gives endpoint (0 for four, 1 for six), request sign, absolute excess and number of trials.

An initial diagnostic counted all 22,894 sixth endpoints, including those with zero delay probability. This included excess five, impossible after a sharp second transfer. Filtering for strictly positive weight leaves 11,533, exactly the number of sharp second transfers. The full book digest and all six exact sums were identical on replay.

### Finite bounds

Under the [same ticket assumption](ELAPSED.md), take $N=22894$ and $t=\log(200)$. Use Hoeffding radii $b\sqrt{t/(2N)}$ for the first three with ranges $b=1,4,6$. For a centred reading bounded in magnitude by 144 and variance at most $v$, use the two-sided Bernstein radius $c+\sqrt{c^2+2vt/N}$ with $c=144t/(3N)$. Each of the five error probabilities is at most .01.

At four the absolute excess is at most three. For a fixed side and port let $a,b$ now denote the outward probabilities at excess magnitudes one and two. The [exact check](test_elapsed.py) gives $ab>13/100$ for each of the 24 choices. The two next weak readings are $9/a$ and $3+18/(ab)$, both below 142. Thus the reading lies in $[-1,142)$ with mean 3 and variance at most $144\cdot4=576$.

With positive weight a sharp second transfer limits the excess at four to magnitude one and at six to at most three. The early reading is 3 or $-1$. The centred change is bounded by 144. Bound the second moment by replacing $w^2$ by $w$. Conditional on a weak fourth request, a sharp fifth gives squared change 9. Two weak requests at four and five followed by a sharp sixth give 16. With weak requests throughout, only two outward steps give a change. The conditional second moment is therefore

$$
9/2+16/4+ab(18/(ab))^2/4=8.5+81/(ab).
$$

A sharp fourth gives second moment 8 since the two possible changes are 0 and 4 with equal probability. Weighting by the selected proportions and using $P\le3/8$ gives a variance bound of $(3/8)[(2/3)(8.5+81/.13)+8/3]<160$.

~~~sh
python -B -m model.candidate_laws.janus_balance.alternating.stopping
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/alternating/test_elapsed.py
~~~
