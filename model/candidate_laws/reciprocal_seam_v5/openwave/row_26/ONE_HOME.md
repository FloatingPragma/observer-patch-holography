# One binary detector identifies the launch and a clock offset

**2a · U asks only “occupied here?”** With no source tag, probe sign or
start appointment, U recovered all eight hidden offsets and predicted
64 later frequencies at T to within .000095 in the simulated check.
Each date uses fresh copies. Repeatedly looking at the same copy
would disturb the release. The [sequence test](VISIT_STRINGS.md)
models that disturbance explicitly. A [smaller bank](SHORT_CLOCK.md)
suffices for the five tested programmes.

**2b · Which clocks agree?** U can synchronize its origin with a
specified launch in matched comparisons. One exceptional pair can
hide an entire appointment even with perfect future observations.
No value in seconds or conversion to light travel time is assumed.

[Plan](ONE_HOME_PLAN.md) · [Recovery](one_home.py) ·
[Counts](one_home.json) · [Exact rank and control](test_one_home.py)

## One question instead of an angular detector

Use [the ten homes and launch procedure](RAY_TRANSPORT.md) on
v5 Level 202 job `20261216-v5-r13952-02`, shot 0, fork 204. The
receipt binds the manifest and extract. U is 1600534729 and T is
1600534550. After their UT meeting, U meets C while T meets H.
Count that local encounter once. Stop either receiver here on
separate copies. The two remaining layers do not touch U or T.
Never infer a duration from the controller's list index.

The [five delivered alternatives](HELD_PHASE.md) and two independent
probe positions span ten dimensions. A single terminal probability
is a linear comparison on the 100 real coordinates of a Hermitian
input. Trace supplies one comparison. The earliest 99 binary settings
therefore suffice if and only if all 100 comparisons are independent.
Even allowing arbitrary delivery on the eight seats, with the probe
still on HY, only the number of settings changes.

| Allowed joint input | Dimension | Settings at U | Exact rank with trace |
|---|---:|---:|---:|
| Five delivery modes and HY | 10 | 1–99 | 100 |
| All eight delivery positions and HY | 16 | 1–255 | 256 |

The [check](test_one_home.py) uses integer real and imaginary parts,
with two inverted modulo 1009 in the release. For the permitted
embedding $J$, one full list $W$ and occupation $P_U$, stack the
entries of $J^*W^{*n}P_U W^n J$ with $J^*J$ for trace. Reduction
modulo 1009 gives full rank, proving the claim over the reals.
Any missing traceless direction admits small opposite perturbations
of the uniform mixture. This gives minimality among independent
binary settings for arbitrary mixtures on each support, with known
origin. It does not assert that every mixture can be prepared.
With TH shut U cannot even distinguish the two starting probe seats.

## What if U joins late?

On the ten-dimensional support suppose U missed $j$ full lists
before counting, $0\le j\le7$. Let $D_j$ be the 230 comparisons
starting at $j+1$. Every juxtaposition $[D_j,D_k]$ for $j<k$ has
rank 200 for $k-j\ge2$, by the same exact test. Thus no normalized
preparations can agree for those two offsets. For adjacent starts
the rank is **199**. The missing comparison has an exact explanation.

Use letters for occupied alternatives in the [registration](RAY_TRANSPORT.md).
Up to overall phase, one unobserved list carries
$$
 (D-iZ)Y/\sqrt2\quad\longmapsto\quad
 (D+iB+X-iZ)(H-iY)/\sqrt8 .
$$
Both products belong to the support. They agree at every subsequent
stop if the left one starts one list earlier. This single relation
spans the kernel, so these two projectors are the only normalized
confusion for that pair of offsets. The supported vectors are
mathematical controls. Each has equal even and odd weight on the
four source pairs and coherence between them. The five actual
[preparations](JOINT_RAY.md) mix active and blank alternatives
without that coherence.

## Test on finite records

For each pair of possible starts choose one linear combination of U's
rates. Require it to read $I$ under the smaller offset index and
$-I$ under the larger index. For adjacent indices replace each $I$
by $I-P$, where $P$ is its own ambiguous projector above. These targets
annihilate the kernel, so the coefficients exist. The correct sign
then has expected magnitude at least ½ for any input without odd-even
coherence. Indeed pinching either exceptional projector into those two
blocks leaves largest eigenvalue ½. Do not choose a winner if the
other possibilities cannot be excluded.

Use 230 independent binomial counts per offset, each for $n=2^{28}$
prepared copies. The calibration supplies the operators, without
any input probabilities or start label. Draw eight offsets in random
order and cycle through the five preparations. Reserve T's next
eight frequencies per experiment. For each inferred offset predict
these from U's counts alone by linear expansion on $D_j$.

For coefficients $w$ take allowance
$\|w\|_2\sqrt{\log(1920\cdot10^6)/(2n)}+10^{-9}$, appending a
coefficient −1 for each held comparison with its own independent
T bank. The last term covers the checked numerical residual on a
trace-one input. Hoeffding and a union bound cover all tested
pairs and all eight possible prediction choices per bank, with
failure probability at most $10^{-6}$. No independence between
predictions using the same counts is needed.

The largest offset allowance was .01068 rounded up. The smallest
remaining margin against any rival was above .86. All 64 T predictions
passed with allowances below .000335. These trials test finite
resolution under the computed law. They do not date the archival
opening by extrapolation.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_26
.venv/bin/python -B -Werror -m "$p.one_home"
.venv/bin/python -B -Werror -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_one_home"
~~~
