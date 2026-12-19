# Can an electric reading change the next transfer?

**Only in a separate construction here.** In a calculation on
Spindle, two runs with shared noise and opposite electric pulses
give identical transfers across 262,560 contacts. Feeding back one
recorded sign changes 19 of the 41 first eligible comparisons where
the pulse reverses that sign.
The quiet records also distinguish the feedback. They allow zero
extra tendency to keep the last transfer from reversing.

[Changed instrument](apparatus.py) · [Collider replay](run.py)
· [Manifest](manifest.json) · [Contact reader](records.py)
· [Tests](test_response.py) · [Statistics](report.py) · [Readings](results.json)

## 1 · What changes

Start with [Spindle](../README.md). Each seam records an opening
pair and an electric close. Write \(M=(lo+hi)/2,\;Z=(lo-hi)/2\).
A field shift in both openings cancels from \(Z\), which chooses
who receives the spare unit at an odd total. Thus in matched noise
the entire load and stopping history is unchanged under a pulse
which modifies only the electric field. This follows by induction
through each appointment and then through each write.

In the variant subtract \(r\,\mathrm{sign}(C)\) from the lower
opening and add it to the upper opening, where \(C\) is the
previous close. Leave the first opening alone. Use \(r=1\)
in units of the central change of one load transfer. This is a
design choice. Both the comparator and the hand turn see the
altered contrast. There is no new dynamical register. The original
law uses \(r=0\). The choice reuses the noisy closing report, so
conditioning on the whole transfer history can now bias previous
closing errors. Do not apply native clock estimates to the variant.

**Settlement.** For either choice each possible odd winner has
conditional probability at least \(\Phi(-1/\sqrt3)>0\) under
the declared independent Gaussian draws. Strict repairs remove a
vacancy and a double. If both remain, take a shortest path between
opposite marks. Its interior contains only singles. Hold odd pairs
in place except for one advance of the vacancy along that path
per write. Either another strict repair occurs or the pair reaches
adjacency and must settle. Finitely many such choices have a
uniform positive probability on a fixed finite connected sphere.
Repeating bounded blocks gives almost sure settlement in the ideal
draw model. Every recorded run has its own actual stop.

**Pulse control.** In addition to quiet runs, use both signs of one
external central circulation around each corner after the first
drift and before its closing report. Follow the smaller neighbour
from the smallest home. The sum \(J\) has entries 0 and ±2,
\(D J=0\) in the [balance convention](../../unison_loom/BALANCE.md)
and \(\|J\|^2=792\). It supplies no net load. It costs work.
In the [kinetic normalization](../../unison_loom/ACTION.md)
the immediate change of electric energy for a pulse \(\pm JY\)
is \(\pm e\cdot J/6+\|J\|^2/12\), where \(e\) is the central
value before injection. The mean over the pair is 66 in these
units. The drive is supplied by the experimenter.

## 2a · What the receivers can read

Use complete L2 settlements 114093 through 121093 in steps of
1,000. For each of the six settings check both sealed copies at
homes 0 and 319. Order contacts by their two local slots. Evaluate
the next result using the two actual before and after words. If
\(x,y\) are the earlier loads and \(u,v\) the later ones in
lower then upper address order, the signed mark at an odd
appointment is \(q=x+y-2\). The winner \(W=u-v\) is ±1.
The lower gain \(f=u-x=(W-x+y)/2\) determines the transfer.
The two signs of \(q\) move in opposite directions for the same
change in gain.

**Quiet experiments, one history at a time.** Use every odd
appointment after the first write through the stop. At the
moment of the decision the earlier report and the mark are
known. The fresh half-contrast has variance three. Thus
\(\Pr(-W\,\mathrm{sign}(C)=1)=\Phi(r/\sqrt3)\).
For \(k\) successes among \(n\), keep probabilities \(p\) with

\[
 \mathrm{B}(k+1,n-k+1)/(p^k(1-p)^{n-k})\le1000.
\]

This mixes Bernoulli likelihood ratios over a uniform alternative.
Predictable selection and stopping preserve its expectation bound.
Expose earlier appointments before the current draw. The same
calculation applies to each signed mark. The two settings share
noise and the copies are counted once.

| Law | Hits / opportunities | Estimated feedback | Outer range |
|---|---:|---:|---:|
| Native | 10,171 / 20,334 | 0.001 | −0.073 to 0.075 |
| Variant | 17,367 / 24,278 | 0.986 | 0.913 to 1.058 |

A second reader uses the sign of the **current mean opening**
instead of the previous close. Its independent noise survives
the change of contrast. Under zero response, even after revealing
this mean, \(U=-W\,\mathrm{sign}(M)\) is fair. The log test
\(0.05\sum U-n(0.05)^2/2\) gives −31.12 and 12.05 respectively.
The latter exceeds \(\log 1000\). This checks an association with
another meter. A rule driven by detector noise can have it too.

**Does a previous transfer matter in its own right?** Compare the
next visit after an odd swap. Discard intervening transfers at
either home and equal nonzero meetings. Split by
\(z=f_{\rm prev}\mathrm{sign}(C)\). If an extra term
\(\rho f_{\rm prev}\) affects the next half-contrast,
the probability of no reversal is
\(\Phi((\rho-rz)/\sqrt3)\). Invert the two success intervals
as above. Average the two probit estimates for \(\rho\) and
take half their difference for \(r\). No fixed feedback value
is needed. The 2,224 native comparisons give
\(-0.310\le\rho\le0.302\). The 2,578 variant comparisons give
\(-0.275\le\rho\le0.339\). This rules against an extra unit
of this specific memory. It does not measure inertial mass.
Each basic interval or log test uses risk 0.001. The 24 quiet
comparisons across settings and mark groupings have nominal
union bound 0.024 under these calibrations. This analysis is
exploratory. The mark order in the JSON is −1, +1 and then both
for the pooled results. Counts give trials, hits, the signed
opening score, closing and opening sign agreement sum, then
trials and successes for \(z=-1,+1\).

## 2b · Matched intervention on the law

Use common draws and identical preparations across all arms.
The first contacts, hand signs and loop reports agree. Both the
first closing and the second mean opening shift by the known
pulse. For the second write select the 60 odd driven contacts
with slot zero at both homes. No other appointment could yet
have changed their loads. At 41 the pulses give opposite closing
signs. The signed difference \(-\mathrm{sign}(J)(f^+-f^-)\)
equals one exactly when the original second half-contrast lies
between −1 and 1 on this subset. The variant gives 4 of 13
negative marks and 15 of 28 positive marks. The reference gives
zero. Conditional on the first write the predicted change fraction
is \(2\Phi(1/\sqrt3)-1=0.4363\). The exact binomial 95% interval
is 0.306–0.626. These are matched calculations on the law. An
observer does not possess a second run with identical noise.

The variant makes the detector participate in the decision.
The response was added deliberately. No result here establishes
a force in physical units, a persistent species or a rest energy.

## Replay

The [manifest](manifest.json) SHA-256 is
`97b69cce1894e27f47409f2023af308432203c3f2b1f56bff5a063fd8a44cdbf`.
Use the [Collider](https://github.com/muellerberndt/large-defect-collider/tree/1510d6f5e11f963990f80451bf813f30eab4ccac)
checkout at that revision, pinned Python requirements and an empty
output location. The forward services run in the Collider. Python
replays a different legal order, compares a complete second
settlement, checks both deliveries and saves all three archives.
Node checks the two native receipts. Compare the numerical results
when platform arithmetic or compression changes byte digests.

~~~sh
p=model.candidate_laws.unison_spindle.electric_response
python -B -m "$p.run" copy /path/to/large-defect-collider --workers 3
python -B -m "$p.report" copy results.json
python -B -m pytest -q model/candidate_laws/unison_spindle/electric_response
~~~
