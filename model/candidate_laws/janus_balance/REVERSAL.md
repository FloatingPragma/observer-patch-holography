# Which memory can supply the clock?

One earlier sign changes the answer. Pool the signs and every faithful two-qubit reference with unbiased local readings predicts equal responses under a reversal of modular time on the probe below. Keep the sign as a preparation label and the two selected references predict different readings. In 80-home books a sensitive comparison gives $+0.461$ in one order and $-0.983$ in the other. A control stays near $-0.6$ in both orders.

[Plan](REVERSAL_PLAN.md) · [Calibration](reference_signs.json) · [Forecast before probe releases](REVERSAL_FORECAST.md) · [Service](reversal.py) · [Independent replay](reversal_trial.py) · [Probe receipts](probe_signs.json) · [Tests](test_reversal.py)

This is the experimental Janus Balance service. Janus is the reference candidate and the final law is open. We test an identification of a particular switch action with a modular step. The service supplies the action. Its trigger is a delivered mark. A duration in proper time remains open.

## 1 · Substrate

Each home opens with the [three-sign detector](JOINT.md) on independent uniform directions and retains a turn $R$ in frame 0. For native question $k$ it asks $Rk$ of a new fair direction and records the sharp sign $a$. The two reset directions are then $aRk$ and $-ak$, as in the [relation experiment](RELATION.md). Both choices of the later experiment use this same opening. Neither needs the private directions used to obtain $R$.

In the calibration, choose $k$ uniformly from 4 and 5. Ask a sharp question at 4 of the first reset and at an independently chosen 4 or 5 of the second reset. Call their signs $x,y$. The readers group replies by $d=-a$. The public journal keeps the entire sequence.

In the probes choose $k$ uniformly from 0 and 1. The first neighbour in contact order has delivered a fair opening mask. On plus, change the second sharp setting 0 about ports 0 then 1. On minus, change it about 1 then 0. The order is available to the reader from that neighbour's own packet. Record the second sign $b$. The product score is $-ab$. These are settings at the same home in successive comparisons. They require no distant correlations.

## 2a · Observer measurements and effective fields

### Why the pooled reference fails

Test the two-qubit representation of the joint signs, with the three Pauli axes on each input. A native sharp sign along direction $u$ has observable $u\cdot\sigma$. The six axes span three dimensions. At fixed $R$, the original signs have zero local means and product mean $-u\cdot Rv$. Their density in this representation is the singlet with one input rotated. The score is a product observable up to sign.

Let $J$ be complex conjugation followed by $\sigma_y\otimes\sigma_y$. It reverses all single spin observables and fixes all products. Every density with both local triples zero is fixed by $J$, by expansion in the Pauli basis. This applies to every mixture of the original retained turns. It also applies to the probe density $D$ at each fixed $R$.

For any faithful reference $\rho$ of this kind and fixed product score $C$, the real quantity

$$
f(t)=\operatorname{tr}(D\,\rho^{it} C \rho^{-it})
$$

satisfies $f(t)=f(-t)$. Conjugate the trace by $J$. The states and observable stay fixed and the two imaginary powers reverse. The argument allows arbitrary two-body correlations, any step size and every phase alias. It needs the **same** reference, probe and tested observable at the two signs of the step. The choice of order is independent of the preparation. An order-dependent change to the probe or the grouping would break this comparison.

For the calibration pooled over signs there is an independent check. The four turns are uniform since the inputs at opening are independent uniform directions. Their sum as rotations is zero. At fixed $k,d$ the first direction $-dRk$ therefore averages to zero and the second remains $dk$. In the product interpretation the first averages to $I/2$ independently of the second. Pooling $d$ also makes the second maximally mixed. The pooled reference $I/4$ would give no response at all to modular time.

### What changes with one selection

Write $u_j$ for direction $j$, $g=u_0\cdot u_1=u_4\cdot u_5=1/\sqrt5$ and $m=(u_4+u_5)/2$. At fixed $d$ and grouped over $R,k$ the same reset gives

$$
\rho_d=\frac{I}{2}\otimes\frac{I+d\,m\cdot\sigma}{2},
\qquad |m|^2=s=\frac{1+g}{2}.
$$

The single-input sharp rule gives $\mathbb E[dy]=s$ and zero for the means of $x,y,dxy$. The full operator follows within the stated preparation and product description from the two directions and uniform mixture. The four measured means alone would not reconstruct an arbitrary two-qubit state. An observer retaining the tag and question as separate conditions can distinguish finer preparations. The selected reference is faithful only after the indicated grouping.

The two changes of setting are half turns of the sharp response about $u_0,u_1$. Each axis is perpendicular to $m$. The product rotates about the line of $m$ by principal angle $\alpha=\arccos(2g^2-1)$. The sign depends on order. The log eigenvalue gap of the second factor is $L=\log((1+\sqrt s)/(1-\sqrt s))$. The Pauli conjugation rule gives exactly these two rotations at modular parameters of magnitude $\alpha/L$, with the sign set by orientation. Switching $d$ reverses the action. The principal value is $0.879735$ to six decimals. Only a choice of branch specifies this value. Full turns cannot be counted by this test.

Thus selecting a sign supplies a consistent reference for the [earlier single-input clock](MODULAR.md) on the second member of a pair. It does not show that nature selects this reference. The packet mask in the probes selects the order independently of the earlier sharp sign. It never prepares a reference. The question changes themselves already predict the same readings without any modular interpretation.

### Predictions from the calibration

Use $g=2s-1$ with $s$ estimated on the reference releases. For $k=0$ the two orders give $2g^2-1$, since each is the inverse of the other. For $k=1$ the first order gives $g$ and the reversed order gives $4g^3-3g$. These expressions follow directly by applying $v\mapsto 2u(u\cdot v)-v$ twice and taking the product with $u_k$. The tests also sum the implemented switch probabilities for every pair of native questions in both orders.

## 2b · Shared predictions

For each size use 120 calibration and 120 fresh probe releases. The first and last observers agree on all openings. The direct peers supply the later copies. The audit verifies the mark that selected the order, every decision and every receipt through coverage. It reruns the first booking of each condition under all three orders.

| Homes | Mean $dy$ | Interval for principal step magnitude | Port 0 plus | Port 0 minus | Port 1 plus | Port 1 minus |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 0.73167 | [0.62735, 1.10409] | −0.56340 | −0.63415 | 0.52117 | −0.98642 |
| 80 | 0.72417 | [0.76122, 1.00090] | −0.58679 | −0.61411 | 0.46132 | −0.98302 |

For all sixteen sign means the joint 95 percent radii are $\sqrt{2\log(640)/N}$ with $N$ the number of sign pairs. Under ideal independent draws the masks are independent of their own tags. Condition on all masks and probe indices, allowing several listeners to use the same mask. Responses on the separated preparations then use independent tickets. The seeds give deterministic replays. The calibration radii are 0.07338 and 0.03669 rounded up. The probe radii are at most 0.15005 and 0.07503. Both port 0 comparisons remain tied. Both port 1 intervals separate the two orders. The test checks the [forecasts](REVERSAL_FORECAST.md) with propagated calibration uncertainty, including the interior minimum of the cubic.

What fails is the identification of both orders with opposite modular steps of a fixed unbiased joint reference in this representation. Hidden degrees of freedom outside this algebra, a different grouping or an externally changed instrument can evade it. The selected sign and the external switch remain observationally compatible here. There is no independent timing of motion or inference of mass.

## Replay

~~~sh
python -B -m model.candidate_laws.janus_balance.reversal_trial
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/test_reversal.py
~~~
