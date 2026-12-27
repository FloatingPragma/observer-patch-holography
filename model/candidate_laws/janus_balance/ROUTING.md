# Can another assignment of the same comparisons set the second rate?

**Neither shortest second hand can take the first hand's principal modular step this way.** For the rule that retains the tested axes and the private sign, every stationary assignment misses a required sharp contrast by more than 0.01. Even using both private input labels and every logical opening choice still misses exact equality. The second bound is much smaller than the uncertainty in the books.

[Exact enumeration](routing.py) · [Checks and a separate exclusion](test_routing.py) · [First step](REVERSAL.md) · [Two shortest words](RATE.md) · [Joint preparation](PAIR.md)

This is a calculation on experimental Janus Balance, OPH-09. Janus is the reference candidate and the final law is unknown. The [measured comparison](PAIR.md) concerns two particular assignments. The exclusion here uses the exact probabilities of the ideal tickets. It makes no claim that an observer can resolve every distinct probability in a finite launch.

## 2a · Work backwards from one reading

Fix the public history through the first sharp answer. Remove the common sign $d$. Use ordinary signed directions for both resets and independent service tickets. Keep hand A as in the joint test. Suppose one principal step acts by the given rotations on the two local spin algebras and comes from the two marginal references at that same step. Keep all earlier public labels fixed.

Write $L=\log((1+\sqrt s)/(1-\sqrt s))$, $s=(1+1/\sqrt5)/2$ and $\alpha=\arccos(-3/5)$. The first step has magnitude $\alpha/L$. For a second turn of principal angle $\theta$ about $n$, the required magnitude at sharp question 0, in units of $1/\sqrt5$, is

$$
Z_*=\sqrt{5(u_0\cdot n)^2}\,\tanh\!\left(\frac{\theta L}{2\alpha}\right).
$$

Take the orientation with positive projection. Inverting every reset handles the other sign. The [axis calculation](rate.py) obtains the squared projection and both cosines from the switches. The tests bracket $Z_*$ using rational remainders for cosine and exponential. No measured contrast is used to choose the rate.

## 1 · Exhaust the existing axis choices

First let the second direction be any deterministic function of the public history, the first private answer $b$ and the single axis or pair asked of the second input. The [joint bound](PAIR.md) requires the same mean for either $b$. Condition on one of them. The six single choices have weight $(1-D)/6$ each and the fifteen pairs $D/15$ each, where $D=(3\sqrt5-5)/2$. The opening symmetry leaves those probabilities unchanged. A lookup table could choose any of twelve directions at each of these 21 entries.

For either branch collect signed counts on the six unoriented axes. Exactly the integer vectors of one-norm at most the branch size with the same parity are possible. Spare entries cancel in opposite pairs. Write $x$ for the six single counts and $y$ for the pair counts. The six contrasts are

$$
v=(1-D)Gx/6+D Gy/15,\qquad G=I+M/\sqrt5,
$$

where $G$ is the native Gram matrix and $M$ has off-diagonal entries $\pm1$ and zero diagonal. At any question, the scaled contrast $Z=\sqrt5\,v_j$ is a weighted sum of values from $\{\pm1,\pm\sqrt5\}$. This gives 3,339 possible values at one question. Stationarity fixes all six projections from the value at 0 since the mean lies on the rotation axis.

For each resulting target vector $v$ and each of the 6,321 possible $x$, there is at most one $y$. Take the rational coefficient in $\mathbb Q(\sqrt5)$ after multiplying by $60/D$ to get

$$
4y=\operatorname{rat}(60v/D)+5x-3Mx.
$$

The code groups candidates by residues modulo four, checks the count constraints and reconstructs every contrast exactly. A second check sends the witnesses through the compiled comparison probabilities, before and after the word.

| Word | Positive stationary values | Preceding $Z$ | Required $Z_*$ | Following $Z$ |
| --- | ---: | ---: | ---: | ---: |
| 0,1,4 | 74 | $1$ | 1.025614152287888… | $(13-3\sqrt5)/6$ |
| 0,1,8 | 73 | $\sqrt5-4/3$ | 0.954406419524593… | $1$ |

Both bracketing values are attainable. Divide the smaller gap in each row by $\sqrt5$ to express it as a sharp sign mean. The gaps exceed 0.010 and 0.020 respectively. For the second row, the undiluted direction mixture in the joint experiment already gives the closest value **for this contrast**. The modular rate is nonlinear in the contrast.

## 1 · Allow every private opening choice

For a separate bound allow the assignment to see both uniform input directions, the tested axes, any aim choice, the turn index and the orientation mask. Keep the public opening turn and sign fixed. For one axis there are $12^2\cdot6\cdot4\cdot2/8=864$ equiprobable cases in that branch. For two axes there are $12^2\cdot15\cdot2\cdot4\cdot2/8=4320$. The extra factor two chooses between the two eligible aims. The division by eight uses the uniform turn and public mask. Later public labels through the first sharp reply use only this packet and independent decisions. This count excludes the seed, unused random digits, new private draws and other homes' private data.

Every possible scaled contrast now has the form

$$
Z=\frac{a+b'\sqrt5}{8640},\qquad a,b'\in\mathbb Z,\qquad |b'|\le 51840.
$$

Indeed the two signed sums of scaled outcomes have integer coefficient one-norms at most 864 and 4320. Their respective multipliers after clearing the denominator are $35-15\sqrt5$ and $-5+3\sqrt5$. Thus $|b'|\le35\cdot864+5\cdot4320$. Allow every integer $a$. For each $b'$ the test bounds the distance of $8640Z_*-b'\sqrt5$ from the nearest integer. It uses lower endpoints at precision $10^{-15}$ and subtracts the errors for both terms. The resulting unscaled contrast gap exceeds $10^{-11}$ in both cases. This argument needs neither the first enumeration nor joint factorization of the reset distribution.

## 2b · What remains tied

The direct neighbours can compare responses at question 0. The bounds exclude exact assignments in these two finite classes. Their magnitudes need not be visible in the [recorded samples](TAG.md). A new private comparison, an unresolved history, another first reference or a different event law changes the problem. The [calibrated dilution](RATE.md) spends an additional ticket and fixes the second rate to high precision by design. Neither this calculation nor that instrument identifies proper time.

~~~sh
python -B -m model.candidate_laws.janus_balance.routing
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/test_routing.py
~~~
