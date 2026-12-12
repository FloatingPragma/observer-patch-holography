# Can each new report advance a central clock?

**At update 7904 observer 0 receives at least 393/356 as many new
reports in every class as at update 7000.** The nine classes distinguish
the incoming neighbour and the load. Even with a separate fixed filter
for each class, the two central log intervals cannot both be within
4.93% of one positive common interval. This test allows different
rotations and intermediate imbalances.

[Design](DESIGN.md) · [Records and certificates](record.json) · [Reader](read.py) · [Independent checks](test_origins.py) · [Lean bound](Novelty.lean)

## What the journal says

Use the [authenticated first receipts](../../../../late_query/README.md)
on the radius-7904 Level 202 survey of release
`20261203-electric-seams-v1`. Observer 0 at 1597151118 begins with
its own double at version zero. Exclude that initial reading. Count
the 91,149,109 new remote origins in the next 7,904 commits. Each
origin contributes its first recorded home load, delivered through
one of three enrolled inlets. Duplicate copies do not count. The
[record convention](../../../../../../CLOCKS.md) assigns one tick to
a committed update, including when several answers arrive together.
The survey stops while new answers are arriving.

| Update | New origins | Singles | Binary code length |
|---|---:|---:|---:|
| 1 | 3 | 3 | 3 |
| 2 | 5 | 2 | 8 |
| 3 | 6 | 4 | 8 |
| 9 | 24 | 19 | 29 |
| 10 | 24 | 15 | 33 |
| 7000 | 20,333 | 14,570 | 26,096 |
| 7099 | 20,766 | 14,749 | 26,783 |
| 7100 | 20,766 | 14,807 | 26,725 |
| 7904 | 23,099 | 16,576 | 29,622 |

Under the [independent preparation law](../../../../sealed_loads/README.md),
fix enrollment and address deliveries. With n new answers including
m singles, the probability for this **particular addressed list** is
5ᵐ/7ⁿ. Its negative log is one possible information reading. The first
two factors are 125/343 and 25/16807. No positive powers of those two
fractions agree, since matching powers of five and seven would require
3a = 2b and 3a = 5b simultaneously for positive integers a,b.
Thus even allowing different integer durations on one affine clock
cannot make both exact log gains proper intervals. This likelihood
depends on the preparation ensemble. The count test below uses just
the delivered records.

## A direct three-colour comparison

Give a single the code 0 and the other two loads 10 and 11. These are
optimal lengths for a binary prefix code on individual symbols under
the stated preparation law. A shortest code tree has two children at
each internal node and three leaves, so the most probable symbol gets
the one-bit leaf. The code and the choice to drive the following
reader are supplied.

On fresh copies replay the archived loads through the
[three-colour reference](../../reference/README.md) at observer 0.
For every new origin apply one j visit and one b visit, both at π/4
for a single and π/3 for a vacant or double report. A and B at home
are attenuated in turn. The reference survives. Keep the one word
on which the probes always return A. Each active weight is multiplied
by 1/2 or 1/4. At each commit read the two transition directions on
separate copies. The reverse fraction is 16/75 per initial trial.
The forward fraction divided by the reverse gives the retained active
weight u. Every active setting agrees.

| Through update | Cumulative u | Added −log u |
|---|---:|---:|
| 1 | 1/8 | 3 log 2 |
| 2 | 1/2048 | 8 log 2 |
| 3 | 1/524288 | 8 log 2 |

The replay applies each exchange in the first three updates and counts
losses before proceeding. Later code lengths follow by multiplication,
without trying to sample exponentially small probabilities. This is a
simulated reader of the archived lists. The archived program did not time
these pulses. Grant the reader enough resources to process all new
origins in one update. The binary choice removes the
irrational ratio problem, but the log gain per committed tick varies.

## What if a different filter is used?

On the same two-dimensional active partner code let a new report in
class i act by one successful contraction Kᵢ. Keep a single sharp word
and the unfiltered reference. Allow unitary changes of frame, arbitrary
order and noncommuting filters. The singular case cannot continue with
a positive balanced weight. Take a balanced start and end with weights
u and u′. The pure active pair table g obeys gg† = u I/2, so
|det g| = u/2. Each partner visit multiplies g on the right by the
transpose of its contraction. Hence with cᵢ reports in the nine classes,

    d = −log(u′/u) = Σᵢ cᵢ wᵢ,      wᵢ = −log |det Kᵢ| ≥ 0.

Only the endpoint tables must be balanced. The same formula holds for
a fixed three-dimensional logical purification if the unnormalized
endpoint matrices are diag(u,u,1)/3 and diag(u′,u′,1)/3. Their square
root determinants have ratio u′/u. This argument requires a fixed
logical dimension with one operator on each successful branch.

Two updates suffice for nonnegative weights. At 7000 and 7904 the
count vectors in inlet order, each with loads 0,1,2, are

    1913  9596  1898     619  3228  656     321  1746  356
    2151 11026  2104     734  3602  726     415  1948  393.

Every ratio is at least r = 393/356. Thus d₂ ≥ r d₁. If both are
within relative error ε of one positive gain then r(1−ε) ≤ 1+ε,
giving ε ≥ 37/749. [Lean](Novelty.lean) proves the two inequalities.
Updates 1 and 6 give r = 3. Updates 1 and 7904 give r = 1948.
Making the common target arbitrarily small leaves these bounds unchanged.

Even allowing signed weights, append a column of ones to the nine
count columns. The first ten updates have determinant −8. The last
ten have determinant −3,260,782,495,426,110. In each case a nonzero
constant cannot be a linear combination of the counts. The receipt
gives rational coefficients summing to one which cancel all nine
columns. The reciprocal of the sum of their absolute values bounds
the maximum relative error below by 2/17 and about 0.000687 respectively.
Including a separate fixed cost per commit leaves only that cost
for an exact constant slope, with all nine weights zero.

## What the exclusion leaves open

One pair of π/4 visits per commit, independent of its contents, gives
exactly log 2 each time. One pair at π/3 gives log 4. The controls
return both answers on the same journal. The chosen drive sets this
slope. The test concerns a central stationary interpretation consistent
with **each** commit. A process with additional memory, grouping words,
changing response to the address or measuring proper time only after
coarse averaging requires its own comparison. The result gives no
absolute time calibration or value of Λ.

From the research root, append `--mounted` and the release observations
path to the reader to authenticate the complete central journal and
recount every origin.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/recovery/vacuum/origins
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.recovery.vacuum.origins.read
python3 -B -m pytest -q -W error -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Novelty.lean")
~~~
