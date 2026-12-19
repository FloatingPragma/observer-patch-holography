# Can a late observer measure an earlier clock turn?

**Yes, in a comparison of Loom owners with a common later phase
within each delay group.** In sixteen new settlements, fourteen
supply the requested window. The 1,331 eligible local seal signs
limit a constant turn through label 30 to 0.4816–0.5492 radians
per local write modulo a whole turn. Stopping the hand disagrees
with those signs even if the remaining angle is unknown.

[Choice of tests](HOLDOUT.md) · [Reader](owners.py) · [Original comparison](owners.json)
· [New results](confirmation.json) · [New paired clocks](comparison_fresh.json)
· [Loom manifest](loom.json) · [Spindle manifest](spindle.json)
· [Checks](test_owners.py)

## 2a · What the owners disclose

Each owner has a last reset label \(r\), local pulse comparisons
after the reset and a final binary seal sign. Count preparation as
reset zero if the hand never fired during repair. Every exchange
fires the affected home. Thus after the last reset all pulses act
locally, with no transfer of this hand. At its seal the owner adds
one sign to its private record. The experimenter verifies each
[local commitment](../../unison_loom/seal_clock.py) against the shared
digest, including that owner's actual receipt schedule. This is a
comparison of the owners' separate readings. The shared packets at
0 and 319 do not contain everybody's final answers.

Test a window from local label \(l\) to \(u\). Keep \(l\le r\le u\),
so a reset exactly at the end helps determine the later rotation.
Set \(k=u-r\). The free Loom turn is a scalar on the doublet and
the identity on the triplet. It commutes with every local pulse.
The pulse products give the two amplitudes \(x,y\) after removing
the free turn, including the owner's analysing phase in \(y\).
For a constant angle \(\theta\) the plus probability is

\[
 a+\Re(c\,e^{-ik\theta} U),\qquad
 a=(|x|^2+|y|^2)/2,\qquad c=\bar{x}y .
\]

Give each settlement and each delay from last active label to seal
its own complex \(U\), with \(|U|\le1\). This allows any common
later phase, even one unrelated to the earlier rate. The delay
groups here are 22, 23 and 24. Nobody compares absolute start
dates. The grouping still assumes equal suffix rotations within
a group, or the same averaged probabilities with conditionally
independent signs. If every owner has a separate free phase,
\(U_i\mapsto U_i e^{ik_i(\theta'-\theta)}\) cancels any change
of angle. This is the precise cross-owner calibration required.
Spindle's triplet rotation need not commute with its pulses.

## A test that pays for the unknown phase

Condition on the disclosed settings and firing masks. The native
transfer law is independent of hand answers. Use its independent
binary analyser calibration. For each outcome \(Y_i\) take the
Bernoulli likelihood at a fixed forecast \(p_i\) divided by that
at a proposed \(0<q_i<1\). The forecast uses the ordinary turn
\(\pi/6\) for the full interval through sealing. For true plus
probability \(m_i\), the expected factor is exactly
\(1+w_i(m_i-q_i)\), with \(w_i=(p_i-q_i)/(q_i(1-q_i))\).
For a proposed angle the expected product is at most \(\exp B\)
where

\[
 B = \sum_i w_i(a_i-q_i)
 + \sum_g \left|\sum_{i\in g}w_i c_i e^{-ik_i\theta}\right|.
\]

Indeed \(1+x\le e^x\) and each group phase can maximize only its
own real part. Subtract \(B\) from the sum of log factors.
No optimality of the denominator is required. The proposals use
the settings and the reference probabilities only.

* For a stopped clock use angle zero and fit the denominator on
  the two real components of each group phase. A free turn of
  magnitude at most \(\epsilon\) per write, even if it varies, costs
  at most \(\epsilon\sum_i |w_i c_i|k_i\) more, by the chord bound.
* For a constant rate partition one turn into 2,048 cells. At
  each centre use a two-component regression and twelve projected
  likelihood updates to choose the denominator. For cell radius
  \(h\) and \(z_i=c_i e^{-ik_i\theta}\), add
  \(h|\sum_{i\in g} w_i k_i z_i|+h^2\sum_{i\in g} |w_i z_i|k_i^2/2\)
  within each group.
  This bounds the change of its complex sum by Taylor's theorem.
  Retain every cell whose adjusted log factor is at most
  \(\log 1000\). Only the cell containing the true angle needs
  coverage. Numerical margins are explicit in the reader.

The [tests](test_owners.py) sum the factors over all binary outcomes
on a two-group example, vary both phases and check off-centre
rates. A separate direct rotation through the three appointment
slots and delivery reproduces the answers' predicted probabilities.

## 2b · Held observations

The first eight histories informed the choice of denominator and
are exploratory. The [reader and selection](HOLDOUT.md) were frozen
at commit 9c6761bd9 before generating the new Collider starts.
L2-122093 and L2-135093 ended at
30 and 27 writes. Keep them in the manifests. They lack opening 31
and contribute to none of the four comparisons. The other fourteen
paired histories supply 4,480 owners per law. Only the Loom signs
enter this table. The log threshold is 6.908, rounded up.

| Local labels after reset | Eligible owners | Log test against stop | Constant radians per write, outward bounds |
|---|---:|---:|---:|
| 1–10 | 445 | 15.34 | 0.2454–0.7977 |
| 11–20 | 465 | 26.55 | 0.3190–0.6321 |
| 21–30 | 503 | 26.92 | 0.3313–0.7517 |
| 1–30 | 1,331 | 76.02 | 0.4816–0.5492 |

The four sets overlap. Do not sum their scores or owner counts.
Under the stated calibration the four slow-turn tests and four
angle covers together spend at most 0.008 in error probability.
The first three intervals admit a steady angle as well as rate
changes. The final row tests one constant angle. Its tighter
precision depends on that restriction.

**A separate comparison on the same starts.** The [active reader](README.md)
uses 17,018 active signs per law. With the transported hands, the
last to first ratio of radians per electric kick lies in
0.7718–1.2851 for Spindle and 0.6607–1.3693 for Loom. Both
finite acceleration intervals contain zero. The three joint
position and direction tests on the common field have tail
areas 0.830, 0.205 and 0.468. The active comparisons spend
at most another 0.024 under their assumptions. Absolute time,
a cosmological growth rate and an electron mass remain uncalibrated.

## Replay

From the repository root use the pinned Python dependencies and
the [Collider at the booked revision](https://github.com/muellerberndt/large-defect-collider/tree/1510d6f5e11f963990f80451bf813f30eab4ccac).
The first command reads the committed original archive. The next
one creates both new archives in an unused directory, verifies the
legal schedules, compares an independent Python replay and checks
the native Collider receipts. Omit the Collider argument to score
an existing copy. Input digests in the output bind the manifests.
Byte digests may change with numerical or compression libraries.

~~~sh
p=model.candidate_laws.unison_spindle.clock_drift
python -B -m "$p.owners" owners.json
python -B -m "$p.owners" confirmation.json --fresh copy --collider /path/to/large-defect-collider
python -B -m "$p.read" comparison_fresh.json --fresh copy
python -B -m pytest -q model/candidate_laws/unison_spindle/clock_drift
~~~
