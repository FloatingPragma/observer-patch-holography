# Who pays for the first write?

**The energy in the opening links is too small.** On one controlled
Knot opening, even emptying all loop and noncentral field energy would
leave a deficit. Observer 0 can test this with the first closing meters.

[Plan](PLAN.md) · [Run](acquire.py) · [Receipts](receipts.json.gz) ·
[Deliveries](deliveries.npz) · [Reader](read.py) · [Results](read.json)

## 1 · One opening, 128 complete L0 settlements

We repeated the positive small port 1 preparation from the
[paired study](../recoil/MEMORY.md), seed 202612593. The old timing
adjustments end here. Every draw from the first loop meter onward
and every hand draw was fresh. All 128 starts reached consent in
2 to 19 writes, 783 in total. Each Collider run agreed with a Python
replay under the opposite service order. All twenty receivers agreed
on every delivery in each run. We kept all runs regardless of path.

## 2a · Prediction from the delivered opening

On the first active write of each origin, at $\pi/(6\ln 3)$ per write,
observer 0 takes the lower home's gain $f$ on every seam from the
paired words. The incidence matrix $D$ gives the lower endpoint +1.
The [fixed vector](PLAN.md) $v$ satisfies $DD^\top v=q=Df$ and
$v^\top q=53/10$. The reader checks both identities in integers
after multiplying by 60. Thus $w=D^\top v$ has $\|w\|^2=5.30$.

For any central field reading $m$ obeying Gauss balance $Dm=q$,
$w\cdot m=5.30$. The least allowed kinetic energy is
$\|w\|^2/12=53/120$ because $m-w$ is orthogonal to $w$.
Knot starts with zero electric momentum. Its recorded offer contrasts
give two nontrivial five-edge loops with turn magnitude $\pi/6$,
so $V_0=(24/25)(1-\cos(\pi/6))=0.128616$.

Under the [Loom calibration](../../unison_loom/ACTION.md#work-and-stability)
$K+V\ge\|m\|^2/12$. Even the staggered account
$H_* = K+V-h\langle E,B\rangle/2$ satisfies
$H_*\ge(1-3h^2)K\ge\|m\|^2/18$ by completing the square using
$\|B\|^2\le24V$ and $h=1/3$. The respective minimum shortfalls are
**0.313051** and **0.165829** in calibrated model units.

## 2b · Withheld readings

We checked the entire panel's opening and witness before scoring any
close. Only the delivered first closing vector $c$ enters each estimate.
Write $u=e_0-e_3$. Both comparisons use the same meters.

| Reading | Gauss prediction | Mean ± calibrated SE | Sample SE | Three-SE interval |
|---|---:|---:|---:|---:|
| $w\cdot c$ | 5.30 | 5.49985 ± 0.35245 | 0.35213 | [4.44251, 6.55719] |
| $(D^\top u)\cdot c$ | 0 | −0.04927 ± 0.37500 | 0.36874 | [−1.17427, 1.07573] |

With independent unbiased meter errors of variance 3, the primary
standard error is $\sqrt{3(5.30)/128}$. If the opening field alone
paid, Cauchy–Schwarz would bound the primary mean by
$\sqrt{12 V_0(5.30)}=2.86006$ or $\sqrt{18 V_0(5.30)}=3.50285$.
Both fall below the observed lower endpoint. The two projections
test only two combinations of the Gauss equations.

The law prescribes a source. This test excludes funding it entirely
from the opening field at these calibrations. The load preparation,
detectors and resets may exchange energy. The measurements have yet
to identify a payer or establish a gravitational coupling.

## Replay

From the repository root, with the sibling Collider checkout available,
the first command reruns all settlements and compares the saved records.
The other two only need this repository. The archive used Python 3.12.6,
NumPy 2.3.5 and Node 25.8.1. The receipt pins the Collider kernel,
plan and source files. Its SHA-256 is
`5002f8f5ad020a4e875d93d2ca917b536a73ac07cca74a027fcf3554bea34f14`.

~~~sh
python -m model.candidate_laws.unison_knot.funding.acquire ../large-defect-collider
python -m model.candidate_laws.unison_knot.funding.read
python -m pytest -q model/candidate_laws/unison_knot/funding
~~~
