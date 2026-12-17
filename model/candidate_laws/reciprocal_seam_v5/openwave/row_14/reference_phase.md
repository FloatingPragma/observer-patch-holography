# Which charge-dependent offsets can be measured?

**OW-14 and OW-15 · 2a.** A term proportional to the total charge
of an isolated pair produces only a common phase. Give one end a
different encounter first. Five comparisons now recover every relative
phase of a fee indexed by the **active pair's total charge**. A sixth
comparison tests that description. This inference concerns contact 7.
Contact 8 contributes a common phase that cancels. Using the result on
other links requires the same price rule. A price per charge assigned to all
ten stocks at every count remains invisible.

[Replay](reference_phase.py) · [Probabilities in billionths](reference_phase.json) ·
[Checks](test_reference_phase.py)

## Two visits and one terminal word

**2b.** Use the last three [World ten](../baryons/GUIDE.md) homes
1557806851, 1557806850, 1557806862 in v5 job
`20261216-v5-r13952-02`, shot zero. The receipt pins the manifest.
Contacts 7 and 8 have priorities 5 and 43. Supply the same neutral
inventory, two of each label 1 through 5, in new sharp or coherent
layouts. These simulated follow-ups use neither a stationary line
nor a selected colour sector.

On fresh copies of the tail prepare
$(|c4b⟩+z|cb4⟩)/√2$ with $z=1,-1,i,-i$. Hold the remaining seven
stocks in ascending label order. Use zero exterior, joint cumulative
fields in integer thirds, faces and other contacts parked. The two
orders have the same primary load reports. Compare one right visit
alone with one left then one right, counting the middle holder's
visits. Record the terminal charges of $c4b$ per attempt. In these
layouts charges distinguish the relevant orders. No intermediate
detector or joint phase projector is required.

For each bank form $W=(p_1-p_{-1}+i(p_{-i}-p_i))/2$. If the two
orders separately give amplitudes $A,B$ for the chosen word, then
$W=A^*B$. The ratio $W_{both}/W_{right}$ cancels the common entrance
phase and the final analyser turn.

## The held prediction

Let $q_v$ denote label charge, $e=-q_b$, and $S(c,v)$ the retention
amplitude on the first pair with field $e$. Use the [sharp and strict
calibration](../baryons/REACTION.md) on contact 8, transferring the
real exchange $g$ and electric coefficient $χ$ on its short branch.
An active charge fee cannot affect that two-order calibration. Compute
$S$ with $g(I-X)+χ\operatorname{diag}(e²,(e+q_v-q_c)²)$ over one
visit. Identical labels pay only the electric price.

Only retention at the first home can contribute to the terminal
word. During that visit the idle right cut is $e$ or zero. Thus with
an extra generator term $f(Q)$ per active pair of total charge $Q$,
$$
\frac{W_{both}}{W_{right}}=
S(c,4)^*S(c,b)e^{iχe²} e^{i[f(q_c)-f(q_c+q_b)]}.
$$
Use a common charge-only fee across preparations, the registered idle
price, equal exposure per active visit and the same final turn on
the two banks. The last exponential is the residual after division
by the forecast. All phases are modulo $2π$.

| Tail | Compared totals | Measured ratio angle | Residual with phase control |
|---|---|---:|---:|
| 445 | 0, −3 | −.713443 | +.06 |
| 441 | 0, 1 | −.777404 | −.02 |
| 545 | −3, −6 | .834769 | +.06 |
| 541 | −3, −2 | .015579 | −.02 |
| 141 | 1, 2 | .790863 | −.02 |
| 145 | 1, −2 | .079542 | +.06 |

All registered residual angles are within $10^{-8}$ of zero.
The first five edges form a tree on the six totals, minimal for
one phase difference per comparison. The held residual angle for 145 must
equal the residual for 445 plus 541 minus 441. The control supplies
a phase on the second entrance order in the two-visit bank. Direct
matrix replay verifies the same rates for a hypothetical active fee
$f(Q)=.02Q$. A preparation-dependent phase can therefore mimic a fee.
An extra .01 radians on the held bank alone fails the closure.
Retaining which order entered destroys the interference.

## Precision and scope

For absolute error $10^{-5}$ per probability including rounding,
the short-branch calibration gives errors below .000013 in $g$ and
.000004 in $χ$. Each retention amplitude moves by at most
$2|δg|+36|δχ|$ by the unitary perturbation bound. Each measured $W$
moves by at most $√2·10^{-5}$. Apply $\arcsin(\text{error}/\text{modulus})$
at the computed moduli above .70 for retention, .49 for the right
fringe and .25 for both visits. Add $9|δχ|$ for the idle phase.
The total is below **.00062 radians per contrast** and .00248 for
the four-term closure. This assumes calibrated quadrature spacing,
handedness and a common phase origin across matched copies.

For $f(Q)=ξQ$, 441 alone tests $ξ$ modulo a turn. Conversely
$ξ\sum_{i=0}^9 q_i=0$ at every count, also during any leakage.
That redistribution still shifts a charged nine's assigned price
against its companion. The experiment constrains contact costs.
It leaves the [isolated mass reference](../baryons/REACTION.md) open.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_14
.venv/bin/python -B -m "$p.reference_phase"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_reference_phase"
~~~
