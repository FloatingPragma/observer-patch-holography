# Which clock predicts the next receiver's tag?

**In 131,072 simulated launches the fixed step of 1/16 radian per
approval outscored every constant step per question by 32.49 natural
log units.** With a separate question rate for each price the margin
was 10.83. The lower price alone was inconclusive.

[Preparation and exact inversion](FREE_STOP.md) · [Sampler](free_stop.py)
· [Histograms](free_stop.json.gz) · [Scoring code](stop_score.py)
· [Full lottery](stop_check.py) · [Unconditional records](stop_check.jsonl)

## 2a · Observer reports

Start when the first question of both 0 and 4 moves the sign from 0
to 4 and the displaced single gives tag 4 at 0. From the next question
at 4 keep every approval $k$ and wait $w$ through the first exit.
If 4 and 7 cancel, keep the setting and 7's tag. Combine 0 and 3 into
one response and keep 1 and 2 separate. No exit or duration is set
in advance. This trial samples the distribution **given the start**.
The separate full lottery below checks the start itself.

| Reserve $Q$ at 4 | Starts | Cancellation with 7 | Load with 0 | Outbound payment |
|---|---:|---:|---:|---:|
| 3 | 65,536 | 32,870 | 32,666 | 0 |
| 19 | 65,536 | 29,107 | 29,604 | 6,825 |
| Total | 131,072 | 61,977 | 62,270 | 6,825 |

There were 404,046 approvals and 475,575 waits on 4's clock. The
two cancellation settings occurred 31,028 and 30,949 times. The
other two exits have no tag at 7. Their likelihood ratios equal
one because the compared rules predict identical counts and exits.

## 1 · How the sample was drawn

There are 32,768 launches per reserve and sign $s=\pm1$. The work
answer at launch has no effect on the arriving ray. Use one
representative answer in the full instrument. The sampler then
draws each question at 4 from 165 equally weighted slots. Each
setting of the two load encounters has 13 slots. Six slots allow
an outbound payment above the floor. Partner readiness has fixed
probability $d=\exp[(\gamma-3)/16]$, where $\gamma=(3+\sqrt5)/2$.
The [native checks](stop_native.py) compare the reduction with the
full instrument, including the axial control at 3.

Draw 4's answer from its current hand and apply the corresponding
complex filter. On cancellation apply the port turn, sample the
noisy work meter and then the sharp detector. Only the latter
answer enters the score. The run uses the native operations and
retains neither the path of the hand nor an inferred phase as data.

The archived panels are triples of reserve, sign and histogram.
A cell contains $k,w$, exit code, tag and multiplicity. Codes 0 and
1 denote cancellation settings, 2 and 3 the two load settings,
4 a payment. Absent tags have value −1. Each panel uses a NumPy
generator seeded with [202612221025, Q, s+1]. The SHA-256 of the
decompressed JSON is
~~~
f91f956dd9f6686a32dd691691afcee72f7bd93f01b7aed01250c16af72b57cc
~~~

## 2a · Prediction before reading the tag

Keep all prices, turns, detectors and admission probabilities fixed.
Write $v=U_5(-s\pi/6)e_0$ for the launched ray and $U=U_0((2j-1)\pi/6)$
for the turn at setting $j$. Use the first three components. For
$i=0,1$ let $p_i=\exp[(i-Q)/16]$ and $g_i=p_i^k(1-p_i)^w$.
For response $r$ (ground, 1 or 2), set

$$
 a=U_{r0}v_0\sqrt{g_0},\qquad
 b=(U_{r1}v_1+U_{r2}v_2)\sqrt{g_1}.
$$

Given the setting, sign, price and counts, the prediction is

$$
 P_r(\theta,n)=
 \frac{|a+b e^{-i\theta n}|^2}
 {|v_0|^2g_0+(1-|v_0|^2)g_1}.
$$

The discarded work answers sum to one for each of these populations.
The primary comparison fixes $n=k,\theta=1/16$ from the separate
price calibration in [the derivation](FREE_STOP.md). The competitor
uses $n=k+w$ and fits any signed angle in $[-\pi,\pi]$. A second
fit lets the approval angle vary. The table gives angles in radians
and the fixed prediction's log likelihood minus that of each rival.

| Sample | Fitted per approval | Fitted per question | Gain over best question rate | Gain over zero phase |
|---|---:|---:|---:|---:|
| Pooled | .06168847 | .02299912 | 32.490293 | 146.299 |
| Floor | .05729999 | .04825306 | 2.227515 | 72.731 |
| High | .06778188 | .01872961 | 8.600649 | 73.568 |

Fitting the approval rate improves the pooled log likelihood by
only .024. Its numerical likelihood region at 1/100 of the fixed
prediction lies in [.05045, .07307] radians per approval, rounded
outwards. This is a likelihood comparison on simulated data. The
sample does not resolve the tiny determinant of the exact inversion.

The preselected pooled threshold was $\log(100)=4.60517\ldots$.
Under any particular question rule in the comparison the ratio of
the fixed likelihood to that rule's likelihood has expectation at
most one. Replacing the denominator by the supremum can only decrease
the ratio. Thus an exact gain of at least $\log(100)$ has probability
at most .01 under each such rule, conditional on the counts and
settings. This bound assumes the specified instruments. It says
nothing about odds for Duet as a description of nature.

**Numerical search.** For each observed label the probability is
$P=A+\mathrm{Re}(B e^{-in\theta})$. At the centre of an interval of
radius $h$ put $T=P+|B|n^2h^2/2$. Taylor's bound on the probability
and the tangent bound on its logarithm give the following upper
bound on the log likelihood relative to the fixed prediction $R$,
with cell multiplicities $m_i$.

$$
 \sum_i m_i\log(T_i/R_i)+h\left|\sum_i m_i P'_i/T_i\right|.
$$

Bisect over the entire period, retaining possible maximizers and
all intervals that could meet the likelihood threshold. Refine
the maximizers until the score gap is below .0001. This calculation
uses floating point. The interval arithmetic in the exact inversion
is a separate check.

## 2b · How often did the launch occur?

A separate experiment used the full native lottery from 8,192
openings. Count the first question touching either 0 or 4, including
every miss. When the launch succeeds, follow the run to any exit.
On cancellation also keep the first subsequent reply at 7. These
trials contribute no data to the primary score.

| $Q$ | Openings | Required offer | Approved | Launched | Expected launches | Strict / load / payment |
|---|---:|---:|---:|---:|---:|---:|
| 3 | 4,096 | 183 | 130 | 128 | 158.97 | 64 / 64 / 0 |
| 19 | 4,096 | 218 | 74 | 73 | 58.48 | 28 / 40 / 5 |

The offer alone has probability $13/250$, or 212.99 expected per
price. Conditional on the offer, approval has probability
$\exp[-(Q+1/2)/16]\exp[(\gamma-3.5)/16]$. The probability of tag 4
after that approval is .9814851662. The predicted launch rates are
.03881018 and .01427747.

**The floor run is low by 2.51 binomial standard deviations.**
The upper run is high by 1.91. Much of the floor deficit is already
visible at the offer. Replaying the same seeds reproduces the counts.
These data leave a discrepancy in launch incidence. They do not
establish the absolute rate independently. Both the discrepancy and
the conditioning matter when forecasting a yield per opening.

The full run uses seeds [202612221029, Q, s+1, trial] with trials
0 through 2047 per panel. Each line stores the panel counts and every
successful start as trial, exit, $k,w$, followed for loads by setting
and for cancellations by setting, tag and the next ready bit. The
remaining 7,991 trials missed the start. The script also reports
the offer and approval counts on replay.

This comparison permits a transported oscillator with its own local
clock. Independent inertial energy, the conversion to proper time and
the interpretation of a single sign's rest frequency remain open.

~~~sh
python -m model.candidate_laws.duet.openwave.free_age.free_stop --regenerate
python -m model.candidate_laws.duet.openwave.free_age.stop_score
python -m model.candidate_laws.duet.openwave.free_age.stop_check
~~~
