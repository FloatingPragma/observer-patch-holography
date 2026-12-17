# Can these observers tell whether their distances accelerate?

**2b · Observer clocks and the common history.** Suppose observer 0 makes one
clock mark per distinct home report. If its distance to B accelerates
throughout the observed interval in the comoving description below, at
least **1,199** comparisons must be causally possible beyond those in
the journals. One test concerns B's local version 6,376. A prompt signal
must have access to one end at least **600 local versions** before the
corresponding journal dependency. The clocks need no common origin.

A different clock counts consultations in causal diamonds. At observer 0
even the best four-dimensional de Sitter volume fit needs **70.368%**
relative tolerance. This result allows arbitrary durations per version.
Counting pairs of consultations instead gives a substantially better
scaling test, but fails a comparison between two observers.

[Observed counts](counts.json) · [Implications](results.json) ·
[Input reader](readings.py) · [Clock tests](compare.py) ·
[Volume bounds](diamonds.py) · [Independent checks](test_clocks.py) ·
[Finite inequalities](ClockBounds.lean)

## What the seven receivers agree on

Use the registered [reciprocal seam law](../../../SPEC.md), release
[20261216-recorded-seam-v5](../../../cloud/receipts/campaign.json), job
20261216-v5-r13952-02, shot 0, seed 2026120202.
[Level 202, radius 13,952 plus 96 rings](../../../cloud/receipts/level202-r13952/manifest.json)
has manifest SHA-256
~~~text
e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a
~~~
The [exchanges](../../../cloud/receipts/level202-r13952/journals/exchanges.json)
give both directions of each threshold. Each observer's
[histogram](../../../cloud/receipts/level202-r13952/journals/histories.json)
counts first deliveries by version, ingress and original load. C is observer
0 at offset 1597151118. B is 1565594273. Each starts at its own home
record. The data cover C through 13,952, B through 10,238. Their mutual
threshold is \(d=3728\).

Under the previous-version rule, \(A(i)\) supplies a dependency of
\(B(j)\) precisely if \(j-i\ge d_{AB}\) for distinct receivers on the
protected prefixes. Each step retains an entry or traverses one mutually
enrolled edge. A shortest path attains the threshold. See
[the receipt-shell proof](../../../../../../Lean/Geometry/ObserverReceiptShells.lean),
theorem **new_receipt_iff_graph_shell**, applied with a record at the
chosen origin, and the dependency argument beside
[the common-chart proposition](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/paper/tex_fragments/MATERIAL_CARRIER_MOTION.tex#L22406).
A dependency includes consulting a retained record. It need not deliver a
fresh signal. None of the following optical assumptions is an archived
flight measurement.

## One held comparison for acceleration

Grant a comoving description with shortest fixed optical separation \(R>0\),
conformal time \(d\eta=dt/a(t)\), and \(t\) proper time along each
comoving observer. Use unit light speed, \(a>0\) twice differentiable.
No spatial flatness, value of \(R\), clock rate at B or direct reflection
is needed. Let \(F(t)\) be the earliest possible return at C via B,
so \(\eta(F(t))=\eta(t)+2R\). Then

\[
 F'(t)=a(F(t))/a(t),\qquad
 F''(t)/F'(t)=[\dot a(F(t))-\dot a(t)]/a(t).
\]

Thus \(\ddot a\ge0\) throughout implies a convex return map.
This includes flat static, coasting and exponentially expanding
descriptions. It is a return-time test complementary to the
[three calibrated stretch readings](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/paper/tex_fragments/MATERIAL_CARRIER_MOTION.tex#L22597).

Require just these four positive dependencies to be physically causal.

| Launch at C | Relay at B | Receipt at C |
|---:|---:|---:|
| 0 | 3,728 | 7,456 |
| 6,496 | 10,224 | 13,952 |

Write \(T_j\) for C's proposed proper time, with \(T_0=0\).
The relays bound \(F(0)\le U=T_{7456}\) and
\(F(L)\le V=T_{13952}\), \(L=T_{6496}\).
These upper bounds allow waiting. At the unused launch \(M=T_{3248}\)
the chord gives

\[
 F(M)\le U+(V-U)M/L .
\]

Test equal positive cost per distinct received report. C's cumulative
numbers excluding its home give \(M=15372838,\ L=61558299,\ U=81105150,\
V=284099808\) in these units. The chord falls strictly between the counts
at versions 9,503 and 9,504. For **each** B version \(b=5777,\ldots,6975\)
at least one of

\[
 C(3248)\longrightarrow B(b),\qquad B(b)\longrightarrow C(9504)
\]

must be physically possible. Otherwise the combined optical gap would
be less than \(2R\). Both dependencies are absent. Each \(b\) gives
distinct event pairs. Setting \(b=6376\) leaves each leg exactly 600
counts short of its dependency threshold. Those two deficits refer to
different receivers.

**Allow unequal costs.** Give each of the nine ingress and load classes
any fixed positive weight at C. The same conclusion holds with end
version 9,512, B versions 5,785 through 6,975 and a balanced deficit
of 596 at B version 6,380. To check it, expand
\((T_n-U)L-(V-U)M\) in the weights. Every coefficient at 9,512 is
positive. At 9,511 a diagonal coefficient is negative, allowing a
weight concentrated on that class to reverse the inequality.
These integer bounds are sharp for this chord test.

**Tolerance.** If both legs through \(B(6975)\) are actual optical
misses at \(C(3248),C(10702)\), then \(F(M)>P=T_{10702}\).
The first secant exceeds \((P-U)/M\) and the second is below
\((V-P)/(L-M)\). With unit costs these bounds are 5.59635 and
2.53246. Taking the least first and greatest second ratio among the
nine classes gives bounds above 5.465 and below 2.611 for any positive
mixture. Allow each of the four measured increments its own multiplicative
error within \(1\pm1/6\). The strict first-over-second ordering survives,
since \(5.465/2.611>(7/5)^2\). If both misses are physical, the first
secant and the mean value theorem force growth at a launch
\(t\in(0,M)\) with \(a(F(t))/a(t)>5.465\) at the exact weighted
calibration. The secant decline requires some deceleration on the
sampled span. A journal miss alone does not establish an optical miss.

Such a fit exists on this pair when the scale may vary freely. Choose
\(0<e<1/\max_j(T_{j+1}-T_j)\). Take \(\eta(0)=0\) and on each interval of
length \(b=T_{j+1}-T_j\) set \(\eta'=e+(1-eb)\psi_j\) with a smooth
nonnegative bump of integral one supported inside that interval.
Then \(a=1/\eta'>0\) is smooth and \(\eta(T_j)=j\). Place B's record
\(j\) at proper time \(\eta^{-1}(j)\) and set \(R=d-1/2\). Every
comparison on these two prefixes holds. This construction supplies the
time map at B and does not select a preferred interpolating scale.

**Control.** On the C,B pair give equal durations to *versions* instead,
with aligned starts, \(R=d-1/2\), and \(a(t)=\exp(ht)\) for either
\(h=0\) or \(h=10^{-9}\). The latest \(d\)-step optical gap is at least
\(d(1-13952h)>R\). Every gap of \(d-1\) steps falls short. Both controls
fit the entire pair order. The distinction between one mark per report and
one mark per productive bundle matters. These duration assignments are
test hypotheses.

## Can interval counts calibrate proper time?

The [source-count clock theorem](../../../../../../paper/tex_fragments/SOURCE_COUNT_CLOCK.tex)
and [finite root inequalities](../../../../../../Lean/Time/SourceCountClock.lean)
use an identified event population with a controlled count-to-volume law.
Test two particular populations here. If \(c_r\) distinct origins first
appear at local version \(r\), the inclusive dependency diamond between
versions \(s,s+n\) of that observer contains

\[
 D(n)=\sum_{2r\le n}c_r w_r,\qquad
 P(n)=\sum_{2r\le n}c_r {w_r\choose 2},\qquad w_r=n+1-2r.
\]

\(D\) counts owner and version events. \(P\) counts pairs of distinct
versions in temporal order at the same owner in that diamond. Indeed
each such owner contributes versions \(s+r,\ldots,s+n-r\). They are
productive, since a home at depth \(N\) in the receiver's prefix forces
this owner's reachable depth to be at least \(N-r\). Thus the counts
are independent of \(s\). They are inferred from receipts and the update
rule. Reading a measured volume in them is an additional hypothesis.
In particular \(P(n)=\sum_{i=0}^{n-1} D(i)\) by summing each owner's
multiplicities. The additional power of duration in a pair count can arise
from this identity alone.

Take \(m=\lfloor N/64\rfloor\). Tile the first \(64m\) versions at each
of seven lengths \(km\), \(k=1,2,4,8,16,32,64\), keeping every tile.
For all tiles at one receiver require actual spacetime volume \(V\)
within \((1\pm\epsilon)g A(km)\) for one fixed \(g>0\), using either
\(A=D\) or \(A=P\). Take a single comoving geodesic in four-dimensional
de Sitter space. In static coordinates about it, radial light satisfies
\(dr/dt=\pm(1-H^2r^2)\) and the invariant volume element is
\(r^2\,dt\,dr\,d\Omega\). Integrating both halves of a diamond of
proper duration \(T\) gives

\[
 V_H(T)=\frac{8\pi}{3H^4} f(HT/2),\qquad
 f(x)=\int_0^x\tanh^3 u\,du=\log\cosh x-\tfrac12\tanh^2 x.
\]

Its flat limit is \(\pi T^4/24\). Equal-count tiles at fixed \(k\)
have the same volume bounds. By monotonicity, the volume at their
**average duration** obeys these bounds too. That average is
\(kT_{\rm total}/64\) by additivity. Conversely, equal durations per
version attain this choice for all tiles simultaneously. This eliminates
all unknown unequal clock spacings in the test.

**Sharp fit.** At fixed \(x=HT_{\rm total}/128\), put
\(Q_k=f(kx)/A(km)\). The least tolerance over positive gains is
\((Q_{\max}-Q_{\min})/(Q_{\max}+Q_{\min})\). For \(k>1\),
\(f(kx)/f(x)\) decreases strictly from \(k^4\) to \(k\). Indeed the
logarithmic slope of \(f'(u)=\tanh^3 u\) is \(6u/\sinh(2u)\),
strictly decreasing. Integration by parts writes \(xf'(x)/f(x)\)
as one plus its weighted average on \([0,x]\) with weight \(f'\),
also strictly decreasing.

For the point counts, at the unique \(Q_1=Q_{64}\), all interior values
are higher, with peak \(Q_{16}\) at each receiver. Reducing \(x\)
increases \(Q_{16}/Q_1\), increasing it raises \(Q_{16}/Q_{64}\).
The endpoint fit thus gives the global minimum. The
[rational check](diamonds.py) brackets the crossing by alternating
exponential bounds and the convergent log series with its tail.
For the pairs, \(P(km)/k^4\) has minimum at 1 and maximum at 64.
Any \(H>0\) worsens their extremal ratio. The optimum is flat.

| Receiver offset | m | Points, best 3+1 de Sitter | Points, flat 2+1 | Pairs, best 3+1 including flat |
|---:|---:|---:|---:|---:|
| 1597151118 (C) | 218 | 70.368% | 1.461% | 2.320% |
| 1597151106 | 217 | 70.446% | 1.088% | 1.841% |
| 1597151113 | 217 | 70.479% | 0.944% | 1.632% |
| 1597151119 | 217 | 70.300% | 1.782% | 2.767% |
| 1565594273 (B) | 159 | 68.013% | 11.754% | 15.922% |
| 1565594275 | 159 | 67.509% | 13.732% | 18.526% |
| 1565594284 | 159 | 68.496% | 9.795% | 13.327% |

These are minimum uniform relative volume errors for the stated
families, separately per observer. Flat 2+1 uses \(V\propto T^3\).
For a prediction from one interval at C, the strict pair count grows
from 65,465,665 to 1,150,511,976,594,974. Extrapolation by \(64^4\)
from the first count gives a terminal observation 4.751% above prediction.
No common rate between observers follows from this local comparison.

## Remove even the fixed gain at each receiver

Use a nondecreasing scale factor. Suppose the dependency
\(A(n)\to B(n+d)\) is causal and \(A(0)\to B(d-1)\) is optically
impossible. Then the proper duration from \(A(0)\) to \(A(n)\) is
strictly shorter than from \(B(d-1)\) to \(B(n+d)\).
If B starts this interval first, the conclusion follows from the end
ordering. Otherwise the receiving optical interval is strictly longer
by subtracting the miss from the hit. Since \(d\eta/dt\) is
nonincreasing, the later interval must also last longer in proper time.

Test a common strictly increasing function of a locally rescaled count
as duration. Use this implication from C to B at 64 and in reverse at
4,096. Eliminating both arbitrary positive gains requires

\[
 \frac{A_C(64)A_B(4096)}{A_B(65)A_C(4097)}<1.
\]

The recorded ratios are **1.61626 for points** and **1.84225 for pairs**.
The [complete comparison](results.json) fails in 16 of 42 orientations
for each reader. A unit per version passes this necessary inequality in
all 42. Even independent relative count corrections of 11% for points
or 15% for pairs cannot bring the displayed ratios below one, since
their largest possible reduction factor is
\(((1-\epsilon)/(1+\epsilon))^2\).

The scope is a fixed pair of comoving lines, the stated receipt-to-light
comparison and a specified population or clock. To transfer the optical
test to physics one needs a local duration reference and an independent
prompt-access test, for instance the two legs at B version 6,380.
Neither a modular time calibration for these writes nor an identified
horizon or physical cosmological constant is inferred.

## Replay

From the repository root run

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.research.holography.clocks
python3 -B -m "$p.compare"
python3 -B -m "$p.compare" --cdn
python3 -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_clocks"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v5/research/holography/clocks/ClockBounds.lean)
~~~

The first command checks the deposited projections and proof arithmetic.
The second authenticates and reads the seven public histograms, about
1.2 MB in total. Use **--journals PATH** in place of **--cdn** to read
the corresponding local archive folder. Lean checks the chord, optical
alternative, gain cancellation, error and ratio inequalities. The smooth
kinematics and minimization proofs are given above.
