# Does measured work predict the size of the phase response?

**The response has the predicted sign. Its size in one panel
was larger than predicted.** A fresh panel on that port is
consistent with the forecast. Direct tests of all 15 conditional
and marginal detector thresholds agree with the joint probability
calculation.

[Initial plan](PLAN.md) · [First readings](read.json) ·
[Repeat plan](REPEAT_PLAN.md) · [Independent draws and thresholds](audit.json)

## 1 · A detector pair on a fixed path

Use the [two orientations](README.md) and count
$\pi/(6\ln3)$ per active origin write. The initial sign at
8 changes in the negative full drive at port 1. At port 5
the initial sign at 5 changes in the negative full drive.
All loads, appointments and transfer paths agree throughout.

The phase-sensitive instruments are fixed for this series.
Write T and D for the triplet and doublet columns after two
clock turns. Observer 12 tests T, obtaining A. Observer 3 tests
$(T+iD)/\sqrt2$, obtaining B. These settings come from the
apparatus. Knot samples the joint Born distribution in order
3 then 12. The two signs are compared after settlement.

Put $u=\|P_pT\|^2$ and $v=\|Q_pD\|^2$, using the
[port projectors](../../chime/ports.py). For $\beta=e/3$,
the returned triplet and doublet overlaps are respectively
$1-u+u\exp(i\beta)$ and $1-v+v\exp(-i\beta)$.
On the prepared pair, the imaginary part of the first times
the conjugate of the second gives

$$
 F(e)=-E[AB]=(u+v-2uv)\sin\beta+uv\sin(2\beta).
$$

The [reader](read.py) tests this formula against the two full
transported columns and the recorded analyser rays in each
delivery. The energy comparison uses a **separate** set of
axial detector trials.

## 2a · The first measurements

Each group contains 320 fresh detector and work draws on the
same prepared prefix. At 2–3 the work meter reads $m/6+1/12$
with standard error 0.01614 for each group mean. The table
gives all signs, including both outcomes at 12.

| Port | Incident level | Work | Measured mean of −AB | Predicted |
|---|---:|---:|---:|---:|
| 1 | 0 | 0.09955 | −0.01250 ± 0.05598 | 0 |
| 1 | −0.4 | 0.01663 | −0.07500 ± 0.05583 | −0.11414 |
| 1 | +0.4 | 0.14248 | 0.19375 ± 0.05493 | 0.11414 |
| 5 | −0.4 | 0.03973 | −0.17500 ± 0.05513 | −0.12392 |
| 5 | +0.4 | 0.12914 | 0.28125 ± 0.05373 | 0.12392 |

The work half differences on ports 1 and 5 were 0.06293 and
0.04471, each with standard error 0.01141. Both three-error
bands contain $1/15$ and exclude zero. Substituting six times
the measured half difference for e gives the work prediction.

Pool $-\operatorname{sgn}(e)AB$ over the four driven settings.
The result was 0.18125 ± 0.02750 against 0.11903 from the
preparation and 0.09553 from the work estimates. The one-sided
Hoeffding bound against a nonpositive mean is
$7.40\times10^{-10}$. This planned test establishes direction
under the stated independence assumptions. It cannot resolve
the disagreement in magnitude.

## 2b · An independent repeat at port 5

After seeing the discrepancy we selected port 5 for one fresh
panel. Keep the first result and the repeat separate.

| Port 5 only | Signed mean ± standard error | From drive | From work | Two-sided binomial p against drive | Work residual tail |
|---|---:|---:|---:|---:|---:|
| First 640 | 0.22813 ± 0.03852 | 0.12392 | 0.08324 | 0.00851 | 0.00113 |
| Fresh 640 | 0.17188 ± 0.03897 | 0.12392 | 0.14231 | 0.23208 | 0.50673 |

The last two columns are unadjusted diagnostics. The first
panel motivated them. The [audit](audit.py) computes the
probability of an absolute discrepancy at least as large
as observed under independent detector and meter noise. It
sums over the binomial sign counts and integrates the Gaussian
work prediction on the increasing branch $-2\le e\le2$.
The omitted Gaussian probability is below $10^{-119}$.
Both estimates of the signed mean exceed the drive prediction.
The repeat does not reproduce the size of the first discrepancy.

## Does the simulator implement the prediction?

For each of the five settings the laboratory bisected three
uniform thresholds in separate complete settlements. First
it measured the probability that B is positive. Then it held
the draw for B at 1/4 or 3/4 and measured the probability of
positive A for each B. All 15 brackets contain the respective
predictions within an allowance of $10^{-9}$. At positive
full drive on port 5 they give $0.12390$ to $0.12394$ for the
expected mean of $-AB$, rounded out.

Those 240 acquisitions check the sampling rule at the supplied
settings. They do not give independent natural trials or a
physical test of spatial separation. The control supports
sampling variation as a possible explanation of the discrepancy.
The aggregate sign series alone does not establish a precise
work calibration.
