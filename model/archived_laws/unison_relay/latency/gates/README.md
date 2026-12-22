# How much of the clock turn precedes the return to 5?

**More than 1.99983 nominal periods** in the second comparison,
even allowing free motion of the clock between all appointments
and no upper limit on its total rotation. This is a lower bound
on a calibrated rotation. It requires repeatable timing under
particular changes of preparation and measurement. It leaves
the physical duration and distance open.

[Plan](PLAN.md) · [Acquisition](runs.py) · [Training](receipts.json)
and [records](gates.npz) · [Reader](inverse.py) · [Forecast](forecast.json)
· [Withheld](held_receipts.json) and [records](held.npz) ·
[Check](check.json) · [Independent tests and extended bound](test_gates.py)

## 1 · Why change the instrument?

On the ordinary L0 opening 202612444, the double at 5 leaves for
19 and comes home intact. On write three it reaches 15, then
neutralizes at 10. Its hand crosses at the meeting and reaches
its first detector at 10. The [original measurements](../intact/README.md)
gave almost exactly two turns on the intact trip if each write's
free turn occurred before its contacts. A [different allocation](../split/README.md)
fits all four signs with just 0.974653 periods through the crossing
back to 5 and 1.889306 through the second close, rounded up.
The return and that close are different events.

Keep the [Relay law](../../law.py) fixed. Use three switches at 5
on write two. A adds a half turn to the 19–5 contact where the
double comes back. B and C add half turns on 5–1 and 5–15 after
its arrival. Only the offer errors of 5 are raised. Each setting
keeps the original winners. All other offers, orders, contacts,
electric closes, loop readings and signs except the target sign
are unchanged across the eight settings. Only the phase at 5 and
the uniform input of the sign detector at 10 vary within a setting.

Each sign threshold takes 26 bisections on complete settlements.
There were 546 runs on seven settings and 78 on the last one,
1,872 active writes, 12,480 receiver seals and a service reversal
check on every run. The earlier pilots checked that changing the
settings could leave the rest of the records intact. Each home
uses the interval $\pi/(6\ln 3)$ per active write. These are
repeated controlled measurements on one path.

## 2a · One missing measurement predicted from seven

The digits give A, B, C in that order. Reconstruct the signed
interference $Z=\bar a b$ at 10 from the three thresholds of
the preparation phases $j\pi/2$. In the detector convention
$p_j=|a+i^j b|^2/4$, so

$$
Z=(p_0-p_2)+i(p_0+p_2-2p_1).
$$

Calculate the doublet amplitude $b_0$ for zero free rotation
from the recorded operations. All its clock turns are scalar.
The corrected amplitude $H=\overline{Z/b_0}$ therefore gives the
triplet amplitude times an unknown common phase within each C
setting. We use the registered doublet operation through the read.
No later triplet operation or final clock time is needed to take
the following ratio.

Write $D_{AC}=H_{A1C}-H_{A0C}$. On the triplet the difference
between the B operations is a nonzero multiple of a **rank-one**
projector. Its output always lies on one fixed line. Whatever
linear operations follow it multiply the two projected amplitudes
by the same factor at a fixed C. Consequently, if the times through
B transfer between the two C settings,

$$
 D_{11}/D_{01}=D_{10}/D_{00},\qquad
 H_{111}=H_{101}+(H_{110}-H_{100})(H_{011}-H_{001})/(H_{010}-H_{000}).
$$

The measured denominators exclude zero. Convert back using the
doublet. Here the last row of the experiment was acquired only after
the forecast. Bounds include $10^{-9}$ of numerical padding per
measured threshold. The last column shows the raw brackets.

| Phase | Seven-setting prediction at 111 | Measured at 10 |
|---|---|---|
| 0 | 0.07070969 to 0.07071269 | 0.070711135 to 0.070711151 |
| π/2 | 0.22731576 to 0.22731875 | 0.227317258 to 0.227317274 |
| π | 0.17357566 to 0.17357866 | 0.173577234 to 0.173577250 |

An independent [forward calculation](../../trace.py) with the
signs and closing meters masked reproduces the 624 decisions.
The shorter allocation still fits 000 at this improved resolution.
It misses all 21 thresholds on the changed settings by over 0.003.

## 2b · Which durations are identified?

Let X count free rotation before the return across 19–5, including
the first write. Its single axial encounter commutes with free
rotation. Let Y count the interval from the return to B. Treat
the pulse and link at a crossing as one instantaneous operation.
Keep the times common within the A and B comparisons at each C,
including changes to the preparation phase and detector uniform.
The later timing can differ between the two C settings.

The triplet free turn is the sum of an axial projector and a
transverse projector times a phase. Applying it twice gives
$u=\exp(-i\pi X/6)$ and $v=\exp(-i\pi Y/6)$. After clearing
the observed ratio each comparison has the form

$$
 a+bu+cv+duv=0.
$$

The [planned interval reader](inverse.py) uses $|u|=1$ to
subdivide Y, then encloses X from the argument. On the triangle
$X,Y\ge0$, $X+Y\le2$ it gives $X>1.999354$ at C = 0 and
$X>1.999798$ at C = 1. Both exclude moving 0.01 periods from
before the return to just after it.

**Removing the budget.** This additional [interval check](test_gates.py)
uses $|v|=1$. Put $z=\bar a b-\bar c d$ and
$h=(|c|^2+|d|^2-|a|^2-|b|^2)/2$. Then
$\Re(zu)=h$ and $u=(h\pm i\sqrt{|z|^2-h^2})/z$.
Both branches are enclosed on a 16 by 16 subdivision of the
complex ratio at 160-bit precision. The principal X lies in
(1.99944, 2.00050) for C = 0 or (1.99983, 2.00019) for C = 1,
or in (2.1246, 2.1258) for either. Any nonnegative lift adds
a nonnegative multiple of twelve. These are necessary ranges.
They give no upper limit on the elapsed rotation.

If the clock reads proper time, two wall periods separate the
opening and second close and the lapse never exceeds the wall
rate, the later C = 1 bound leaves less than 0.00017 wall periods
after the crossing. The first close at 19 and second close at 5
then obey the [round-trip optical inequality](../../elapsed/GRAVITY.md)
with one-way distance below 0.01304 wall light periods for fixed
stations. If a changed pulse changes the durations, or the clock
is internal, the physical conclusion need not follow. The
[signal experiment](../README.md) gives a separate reason to
withhold the identification of electric latency with range.

## Reproduction

Run from the repository root.

~~~sh
p=model.candidate_laws.unison_relay.latency.gates
python -m "$p.inverse" train
python -m "$p.inverse" held
python -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_relay/latency/gates
~~~

For new acquisition in a disposable checkout, run the same
module prefix with **runs**, the Collider checkout path and
**train**. Save the training forecast before using **held**.
The driver replaces its corresponding archive.
