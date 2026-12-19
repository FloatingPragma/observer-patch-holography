# Can a fixed quadratic measure of the difference only decrease?

**No.** Two charge paths end at home 494 during write 201. The
subsequent transfer records agree, yet the difference between
their electric and loop readings grows. Every fixed positive
quadratic measure in the class below grows by a factor greater
than 40. This excludes a proposed description of the difference.
An energy interpretation needs additional physics.

[Exact matrices](matrices.json) · [Reader](certify.py) ·
[Independent checks](test_quadratic.py) · [Detection plan](../PLAN.md)

## 1 · Which comparison?

Use the [matched pilot settlements](../../REPLAY.md) 000 minus
100 on L3-1804. Homes 494 and 0 each receive the same active
reports within each history. Use their origins' active writes
with reference step $\pi/(6\log 3)$ in modular units. Only
writes 199–201 have different signed transfers. In the blank
100 minus 110 both sets of meters agree throughout.

This is an exploratory calculation on two executions with shared
meter errors. The [separate test](../listen.py) uses fresh meter
draws to ask what a receiver can distinguish in one history.
This calculation alone gives no detection precision to that receiver.

## 2a · A finite exclusion

Pair the electric close on contact $e$ at write $t$ with each
incident loop report at the opening of $t+1$, before its next
[update](../../../../unison_loom/connection.py). Write $d$ for
the closing difference and $(a,b,c,f)$ for the differences of
the real and imaginary parts of the two loop traces in order,
multiplied by $6/m$ for ring length $m$. Let $s$ be the traversal
sign from the [incidence convention](../../../../unison_loom/BALANCE.md).
Use each convention below separately.

| Convention | Five readings $x$ | Factor $k$ | Test vector $v$ |
|---|---|---:|---|
| Electric reading along the ring | $(sd,a,b,c,f)$ | 40 | $(1,1,1,1,1)$ |
| Loop viewed along the contact | $(d,a,sb,c,sf)$ | 60 | $(3,2,2,2,2)$ |

Sum $x^\top H x$ over all 3,840 incident pairs. Allow **any**
nonzero positive semidefinite real symmetric $5\times5$ matrix
$H$, including cross terms, held fixed across pairs and writes.
The sum equals $\operatorname{tr}(H M_t)$ for $M_t=\sum xx^\top$.

For each $280\le t\le315$ set $A=M_t-kM_{201}$. The minimum
over rows and writes of
$A_{ii}v_i-\sum_{j\ne i}|A_{ij}|v_j$ exceeds 20 in the first
convention and 435 in the second. Hence $\operatorname{diag}(v) A
\operatorname{diag}(v)$ is strictly diagonally dominant with positive
diagonal. This proves $A$ positive definite and
$\operatorname{tr}(H M_t)>k\operatorname{tr}(H M_{201})$ throughout.
The baseline is itself positive definite. Intermediate values
need not change monotonically.

The reader scales each saved coordinate exactly by $5\cdot2^{110}$
before forming integer products. The checks use leading principal
minors and a second ring traversal. The dominance test also tolerates
absolute errors up to $10^{-6}$ per component of $x$. All components
have magnitude below five. Each matrix entry shifts by at most
$3840(10^{-5}+10^{-12})$. Multiplying by $(1+k)\sum_i v_i$
bounds the loss of margin by eight and 26 respectively. This
allowance concerns arithmetic. The noise of independent meters
is much larger.

## 2b · Scope for gravity

The difference can grow in nonlinear dynamics under a common
drive. The two physical energies need not grow. Spatially
varying weights, correlations across contacts, an evolving
metric and energy in unmeasured components are outside this
class. The comparison supplies neither a calibrated stress tensor
nor a gravitational response.

## Reproduce

Use the full pilot directory from the [replay guide](../../REPLAY.md)
as `PILOT`, including the analogue reports. The first command
regenerates the matrices. The final test runs on the saved matrices
without external records.

~~~sh
m=model.candidate_laws.unison_spindle.three_station.after_return.quadratic
python -m "$m.certify" "$PILOT"
python -m "$m.test_quadratic" "$PILOT"
python -m pytest -q model/candidate_laws/unison_spindle/three_station/after_return/quadratic
~~~
