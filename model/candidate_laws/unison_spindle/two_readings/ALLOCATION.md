# Can a random allocation turn a neighbouring meter?

**Yes.** Homes 0 and 319 compare the same 74,260 allocations
in the [384 matched Level 2 settlements](README.md#replay).
The real loop reports give a prediction for each of two
other measurements. Both respond to the allocation, with
strengths consistent with the prediction. The electric
measurement leaves out the allocating contact. Unison Spindle
and Loom give the same reports here. Count each pair once.
The final law has not been found.

[Design](ALLOCATION_PLAN.md) · [Reader](allocation.py) ·
[Measurements](allocation.json) · [Independent checks](test_allocation.py)
· [Algebra](Allocation.lean)

## 2a · What the receivers find

An odd load sum lets a comparison choose which end gets one
extra unit. Use the sign of that comparison to read the
response on the following report. With both ends on their
last appointment, the sign makes no change to any other
transfer in the same report. With an even total the same
random sign makes no change to the allocation either.

Use indices from 8 through the penultimate report. All 384
preparations contribute odd and even cases. The earlier
eight reports and the durations had already been studied.
The [design](ALLOCATION_PLAN.md) at `d3e08ae45` preceded these
scores. This follow-up uses the same preparations.

| Measurement | Sum divided by predicted sum | Common slope still allowed |
| --- | ---: | ---: |
| Imaginary loop reports | 1.086 | 0.890 to 1.282 |
| Electric meters on other contacts | 1.170 | 0.719 to 1.622 |

Intervals are rounded outwards. A slope of one is the
prediction of the calibrated field rule. Each confidence
set uses an error allowance of 0.001 over the random
allocations and detector errors. The slope compares
**conditional means**. The real reading is itself noisy.
The numerical sums describe many preparations. A single
receiver has no noise-free instantaneous gain meter.

| Test at slope zero | Imaginary | Electric |
| --- | ---: | ---: |
| Next report on an odd total | 67.613 | 31.852 |
| Report of the choice itself | 0.983 | −5.735 |
| Next report on an even total | −0.974 | −0.671 |

These are log scores. Reject at or above $\log 2000$, about 7.601. The 492,852 even choices and the
earlier reports give no rejection. With slope one on the
odd choices the two scores are 0.199 and −1.856.
The tests use different detector readings but share the
allocations. The six allowances sum to 0.006.

## 1 · What is randomized?

Orient each contact from the lower address. Let $\sigma$ be
+1 if its opening comparison favours that address and −1
otherwise. The two [opening reports](../../unison_loom/law.py)
have the same mean and independent Gaussian errors. Their
difference gives a fair sign independent of their average
and of the past. This uses the unpulsed experiment. The
first comparison also sets the initial links and is excluded.

Select contacts that are last in both local orders. Their
incoming loads are fixed before revealing any selected signs.
Their appointments are disjoint. Moving those appointments
to the end of the report preserves the local order at each
home and all the transfers.
An odd total splits into two different consecutive loads.
The two possible assignments have the same counts of
vacancies and doubles. Thus the decision to make the next
report is independent of the selected signs. There is no
selection on what happens two reports later.

Each contact has two incident circuits. Greedily in contact
address order retain pairs of circuits with no shared edge
between pairs. This uses only the layout and incoming totals.
Repeat separately for the even control. The [reader](allocation.py)
checks both endpoint codes and their agreement with the
sign on every contact.

## From the choice to the imaginary reports

Let e be the chosen contact, j an incident circuit of length
m and $s_{je}$ its traversal sign. The gain at the lower end
is a fixed offset plus $\sigma/2$. In the [field update](../../unison_loom/connection.py)
it adds the corresponding multiple of
$Y=i\,\mathrm{diag}(1/3,1/3,1/3,-1/2,-1/2)$ to the ledger.
The loop force at this report precedes the drift and does
not depend on the choice. Since Y is central in each block,
the next two noiseless traces take the form

$$
A=A_* e^{i r/18},\qquad B=B_* e^{-i r/12},
\qquad r=\sigma s_{je}.
$$

The offsets can be different at every circuit and report.
They need never be reconstructed. Averaging over the two
signs gives $E[r\Im A]=\tan(1/18)E[\Re A]$ and likewise
with $-\tan(1/12)$ for B. Centred trace errors preserve
the identities. Write $g_j=(2\Im A-3\Im B)/5$. Then
$X_j=r g_j$ and

$$
P_j=(2\tan(1/18)\Re A+3\tan(1/12)\Re B)/5
$$

have the same conditional mean. Replacing the tangents by their angles and multiplying
$P_j$ by six gives the [angular response](https://github.com/muellerberndt/universes/blob/4331218a9b962bc67769ffa2a05c26e7aa1389b8/ANGULAR.md)
$(2/15)\Re A+(3/10)\Re B$. The tangent formula retains
the finite rotation. The measurements here use actual choices
and different preparations from that angular survey.

## From the choice to the electric meters

At the next report let $D_l$ denote the opening average
minus closing plus signed gain at contact l. The gain is
known from both endpoint records. Its subtraction from the
electric increment is essential. The choice at e may change
many transfers on the next report. Projecting the force onto
the trace of the triplet gives, before detector noise,

$$
D_l=\sum_{i\ni l}(2/m_i)s_{il}g_i .
$$

Indeed trace removal in the gradient gives
$\Im A-3(\Im A+\Im B)/5=g_i$. Circulating the product
preserves the trace and reversal changes its imaginary sign.
The weight $6/m_i$ and the kick step $1/3$ give $2/m_i$.
The next transfers cancel before the gradient enters this
equation. The result uses the same sign convention as the
[balance reader](../../unison_loom/balance.py).

For the m−1 other contacts of j form

$$
Y_j=\frac{r m}{2(m-1)}
     \sum_{l\in j,\ l\ne e}s_{jl}D_l.
$$

The contribution from j is exactly $r g_j$. Every other
circuit in this sum avoids e because two distinct circuits
share at most one contact. Its contribution changes sign
in the product with r while its trace is unchanged.
Consequently $E[Y_j]=E[P_j]$. This is a prediction for
independent electric instruments with **no trace reading**
in the outcome. The calculation uses neither an electric
report at e nor a simulated answer for the other allocation.

## Why the confidence sets survive stopping

Sum the two incident contributions before testing. For
a proposed slope b let $u=X-bP$ or $Y-bP$. The hypothesis
is that the two-choice mean of the outcome equals b times
the two-choice mean of P at each selection, given previous
records and unselected inputs. The two possible noiseless
residuals are then opposite. The additive detector errors
are centred symmetric Gaussians of equal variance on the two
choices. Multiplying an error by the sign preserves its law.

At a report the selected circuits have disjoint edge sets.
No selected sign changes the background circuit of another
selected electric contrast. Conditional on the unselected
inputs, the signs and the errors used for different accepted
pairs are independent. Treat each test separately. The next
opening averages use errors independent of the next selecting
differences. Removing the known gain leaves the next closing
error and the force, both independent of that next selection.
Thus the scores through one choice can be formed before
revealing the next choices. The earlier control uses only
the current reports after the same gain removal. No test
conditions on the final count of allocations.

For each sign of $\lambda$, conditional symmetry gives

$$
E[\exp(\lambda u-\lambda^2 u^2/2)\mid\text{past}]
=E[\cosh(\lambda u)e^{-\lambda^2 u^2/2}\mid\text{past}]\le1 .
$$

Multiplying these factors therefore gives a nonnegative
supermartingale starting at one. The probability of reaching
2,000 is at most 1/2,000, including at the observed stop.
Take a union bound over the two signs. Invert this test on
the [specified slope range](ALLOCATION_PLAN.md) by finding
the roots of both quadratic log scores. This costs one
allowance per confidence set. [Lean](Allocation.lean) checks
the finite turn, cancellation and quadratic identities.
The probability argument uses the stated instrument laws.

## 2b · What the comparison establishes

The receivers can distinguish a signed response on other
contacts after a random allocation. This checks a local
source and the normalization of a specific response from
separate records. The same two receivers read both copies
after settlement. There is no measurement of elapsed travel
time between their homes. Neither the response nor a change
of its strength supplies a physical range, a stress reading
or a gravitational effect on an independent clock.
