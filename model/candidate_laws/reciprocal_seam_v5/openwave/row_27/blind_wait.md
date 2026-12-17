# Can two sharp receiver histograms predict a wait at another detector?

**2a · A test across receivers.** Yes for the classical six-choice source.
The [two inverse banks](../row_26/UNTAGGED.md) predict all **184** held
no-hit frequencies at [H and Y](material_rate.md) within .000031. A
coherent alternative preserves the inverse readings and mean delivery
price yet reverses the middle waiting contrast at both receivers.

Use World fork 204, v5 job `20261216-v5-r13952-02`, shot 0. The
[replay](blind_wait.py) checks matching manifest and extract digests,
the eight homes and the two 54-visit words. Both instruments receive
the centre or plus program and a letter $d=(D-B)/\sqrt2$,
$b=(A-C)/\sqrt2$ or $z=(X+Z)/\sqrt2$, followed by the two complementary
exposures. These simulated follow-ups require fresh copies drawn from
the same distribution through those exposures. The archive supplies
the opening and priorities. The enrollment, release and readers are supplied.

* For each signed setting take only the first two four-bin
  [sharp histograms](../row_26/untagged.json). Each receiver spends 162
  inverse visits and reports DB, AC, XZ or UT on every delivery.
* On separate [held banks](material_rate.json), add the H neutral split
  over HY. At each HY appointment after launch H (1600534556) alone,
  or Y (1600534559) alone, tests presence until a hit or 23 misses.
  Neither knows which neutral it saw. The replay compares existing
  independent samples retrospectively. Setting names match the banks.
  No source proportions or individual route labels enter the forecast.

## A score for each answer

At each stop let $q_{ij}$ be the [calibrated miss probability](material_rate.py)
through that stop for route $i$ and letter $j$, and $a$ their six-entry
mean. For inverse $i$, score answers $j=d,b,z$ by
$g_{ij}=(4q_{ij}-2q_{1-i,j}-2a)/3$ and UT by minus their sum.
Add both empirical mean scores to $a$. The result estimates survival
without clipping. The matching inverse returns the letter. The other
gives every pair probability $1/8$ plus $1/2$ on that letter. Thus the
expected sum for input $ij$ is $g_{ij}+g_{1-i,j}/2=q_{ij}-a$.

For $D(n)=S_+(n)-S_-(n+1)$ the [comparison](blind_wait.json) gives
the following predictions and observations in thousandths.

| Bank | 16 | 19 | 22 |
|---|---:|---:|---:|
| H load | 1.128 / 1.118 | −1.177 / −1.180 | 2.077 / 2.074 |
| Y load | 3.406 / 3.394 | −.342 / −.353 | .554 / .548 |
| H transfer | 5.884 / 5.886 | 2.861 / 2.859 | 4.458 / 4.461 |
| Y transfer | 8.737 / 8.739 | 4.286 / 4.286 | 4.173 / 4.168 |

Use $V=\sum_i(\max g_i-\min g_i)^2/2^{26}$ for a forecast, $2^{-30}$
for a held rate. Add contributions for independent banks in a difference.
Hoeffding gives $\sqrt{V\log(1024/10^{-6})/2}$ simultaneously by union
over fewer than 512 comparisons, including forecasts, forecast errors
against held counts and their three-stop contrasts. Reuse across stops
requires no independence. Joint bands are below .000124 per survival
and .000146 per contrast. The bounds assume fixed response columns
and independent trials. They exclude calibration drift.

## What the inverse readings miss

In each loading arm replace absolute masses $7/64$ of plus-program $d$
and $7/64$ of plus-program $z$ by mass $7/32$ of
$(z\pm i d)/\sqrt2$, taking the sign of the intervention. Both masses
are available in each arm. The [echo encoding](../../research/holography/common/settled/scatter/ECHO.md)
gives the minus sign. Two DB visits reverse it. Four extra preparation
visits can give either sign with the same mean DB and AC counts.
For plus use two of each. For minus choose four DB or four AC equally.
AC is empty and every DB visit has the same odd rate. Randomizing the
two signs equally recreates the original diagonal mixture.

For a measured effect $P$, the replacement changes its expectation by
$\pm(7/32)\Im\langle d|P|z\rangle$ including the prior evolution.
The [integer check](test_blind_wait.py) gives zero for **every** pair
under all three inverses and for the summed exchange generator through
transport, also including exposures. The electric term is common.
This matches mean delivery action. Individual prices, encoding costs
against the original setup and interrogation costs need not match.

The repeated miss effect sees the hidden phase. At appointment two the
positive arm gains exactly $7/1024$ at H and $21/8192$ at Y. At 19 the
new theoretical $D$ is +.00016037 and +.00004958 respectively. All three
contrasts are positive at both stations. These are exact-law sign checks,
with the early discrepancy well above the sampling band.

**2b · Limit.** The observed double reversal excludes a common monotone
waiting curve with an affine clock change on the tested loading arms.
The three transfer signs alone do not establish such a clock. No
proper-time standard, areal radius or bending follows. The two-bank
forecast does not cover a third route or arbitrary coherent inputs.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_27
.venv/bin/python -B -Werror -m "$p.blind_wait"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_blind_wait"
~~~
