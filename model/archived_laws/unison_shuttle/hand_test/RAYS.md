# Which input directions can reach the positive hand report?

Each entry gives **observed positive signs / eligible reports**
and the smallest eigenvalue of the mean positive effect in that
group, rounded to six decimals. All 18 groups have full rank.

| Start | Single origin | Double origin | Vacancy origin |
|---|---:|---:|---:|
| 717002 | 228/998 · 0.108689 | 124/510 · 0.073051 | 143/488 · 0.062241 |
| 818010 | 207/796 · 0.114412 | 110/395 · 0.063388 | 118/401 · 0.064741 |
| 919006 | 217/873 · 0.101994 | 108/438 · 0.067990 | 124/435 · 0.065859 |
| 1020040 | 234/872 · 0.111819 | 93/431 · 0.071776 | 121/441 · 0.065927 |
| 1130007 | 214/930 · 0.111182 | 95/428 · 0.065914 | 153/502 · 0.061495 |
| 1240030 | 228/848 · 0.106580 | 102/419 · 0.066837 | 116/429 · 0.069014 |

[Plan](RAYS_PLAN.md) · [Reader](rays.py) · [Spectra and integer matrices](rays.json) · [Tests](test_rays.py)

## 1 · Measured settings

Receiver 1279 uses its sealed active history from each of the
six ordinary L3 settlements. Keep both directions of all
5,317 [paired exchanges](../balance_test/PLAN.md) on labels
2–22, at $\pi/(6\log3)$ on the origin reference per active
write. Check the event labels, endpoints, reset intervals,
origin charges and signs against receiver 0. Count each
direction once. There are 2,735 positive signs from 10,634
reports.

## 2a · Detector calibration

For destination $j$, start with the positive detector bra
$\langle T_j|$ of [the hand reading](../../unison_weave/law.py).
Work backwards from the report. At each label multiply the row
on the right by the [ordered operations](../balance_test/pairs.py)
then by the nominal [free turn](../../unison_spindle/law.py).
The last label includes both sides of the actual crossing.
Earlier labels stay at the origin, back to the first free turn
after preparation or reset. Denote the resulting row by $r$.

The squared overlap $|r\,\mathrm{PLUS}|^2$ agrees with the
[original forecast](../balance_test/records.json) within
$10^{-15}$ on every report. The squared norms in the three-
and two-dimensional blocks both equal one half within
$3.5\times 10^{-15}$. The sign outcomes only enter the
count and agreement checks.

## 2b · A uniform bound on the recorded settings

For the $n$ rows in one group set $F=\sum r^\dagger r/n$.
Any fixed unit input $x$ has average predicted positive
probability $x^\dagger F x$. The lower bound is the least
eigenvalue. It concerns every fixed input under the same
calibration. Only PLUS was prepared here.

For an independent numerical check round each real and
imaginary component to multiples of $2^{-36}$. The saved
integer matrices are the real and imaginary parts of the
rounded mean effect multiplied by $n2^{72}$. The tests
verify strict positivity after subtracting $0.001I$ as
planned, and after subtracting $0.061494I$ as a tighter
summary chosen after inspection. They check the leading
principal minors of the realified matrix using integer
arithmetic. Repeating one detector row fails even at zero.

Rounding a computed row changes it by at most
$\epsilon=\sqrt{10}\,2^{-37}$. The change in the mean
effect has operator norm at most
$\epsilon(2\max\|r\|+\epsilon)<10^{-10}$. This covers
rounding the reconstructed rows. The calculation uses the
nominal floating-point propagation and the supplied common
input basis. Distinct inputs selected for each setting,
extra decoder measurements and other coherent rotations
need separate tests.

~~~sh
p=model.candidate_laws.unison_shuttle.hand_test
python -m "$p.rays" ../runs/shuttle-L3-{717002,818010,919006,1020040,1130007,1240030}
python -m pytest -q model/candidate_laws/unison_shuttle/hand_test/test_rays.py
~~~
