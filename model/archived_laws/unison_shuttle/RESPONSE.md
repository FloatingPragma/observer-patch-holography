# Does the field change the transfers?

[Plan](PLAN.md) · [Reader](response.py) · [All scores](response.json)
· [Independent recount](test_recount.py) · [Isolated moves](exits/README.md)

## 1 · Change the field and leave every fresh comparison sign alone

On the eight L2 openings run each law quietly and with either
direction of the [same circulation](../unison_spindle/electric_response/apparatus.py).
The experiment adds an external impulse $\pm J$ after the first
drift. Each ring contributes one unit. The signed sum vanishes
at each home and $\|J\|^2=792$. The two arms share the same
random inputs. They settle separately. On write two the
differences of the two openings agree between arms. The
difference of their averages equals $2J$. Thus the extra
field is detected and the signs deciding the odd splits agree.
The first transfers and the entering loads on write two match.

## 2a · Read all 480 contacts on write two

Use the signed projection $-J\cdot(f_+-f_-)$ of actual gains,
including collisions, zeros and holds. A positive value is the
direction that lowers the linear electric cost in the drive.
This number is in current and drive units. It leaves the energy
of the apparatus and the other terms in the action unpriced.

| L2 | Shuttle forecast | Recorded | Changed transfers | Changed end loads |
|---|---:|---:|---:|---:|
| 114093 | 64.73 | 74 | 60 | 33 |
| 115093 | 64.53 | 60 | 48 | 30 |
| 116093 | 64.66 | 66 | 49 | 36 |
| 117093 | 54.67 | 84 | 66 | 42 |
| 118093 | 52.12 | 56 | 52 | 29 |
| 119093 | 36.83 | 24 | 30 | 22 |
| 120093 | 60.28 | 86 | 62 | 32 |
| 121093 | 60.80 | 54 | 52 | 30 |
| External sum | 458.62 | 504 | 419 | 254 |

Spindle gives zero in all four columns on every start. The
observed changes in Shuttle concern who meets whom first. No
directional advantage was added to the coin. These comparisons
are paired, with no claim of independent errors across settings.
The separate [first-exit test](exits/README.md) checks a finite
distribution conditional on reaching those opportunities.

## 2b · Predict all later writes from the preceding records

For either order take the actual entering loads. At each contact
replace the two numbers by their average and record the change
in the lower home as $\mu_e$. Since the conditional expected
change is linear, this gives the exact conditional mean of each
signed current in that pass. It predicts neither the realized
path nor the expectation of the *next* pass with unknown priorities.

Set $w=\mu_{\rm Shuttle}-\mu_{\rm ballot}$. For each model score
$w\cdot(f-\mu)$. Start one backward value at zero at each
home at the end of the pass. In reverse order put
$r=w_e+v_i-v_j$ and replace $(v_i,v_j)$ with
$(v_i-r/2,v_j+r/2)$. The [backward identity](Order.lean)
expresses the score as the sum of $r$ times the local gain
minus its conditional mean at the meeting. This innovation is
zero or a fair $\pm 1/2$. At fixed positive scale $\lambda$
subtract $\sum_e\log\cosh(\lambda r_e/2)$ from either signed
score times $\lambda$. Charge every contact even if the actual
total was even. The exponential then has conditional expectation
at most one under the model being tested. Products through the
consent stop retain that bound by nonnegativity. Average over
the [seven fixed scales](PLAN.md) before taking the log.
Use each sign separately.

Across the 48 histories, the largest log score against the
order actually used is 0.45 rounded up. For every individual
history the other order has a log score above 72 in one
direction, compared with the exploratory threshold 9.21.
The earlier records enter each conditional forecast afresh.
This tests two specified orders and does not select a unique law.

As a separate check, measure $-w\cdot Y/6$ where $Y$ is the
fresh opening average. Its conditional detector variance is
$\|w\|^2/12$. The independent averages never set priorities
or decide the sign. This gives the change favouring Shuttle
in the projected **linear** cost at those same inputs.
On the quiet Shuttle histories the external sum is
$320.94\pm14.00$. On the quiet Spindle inputs it is
$319.71\pm12.76$. The [fresh Shuttle check](quiet/forward.json)
gives $434.23\pm16.68$. The quadratic transfer cost, field
evolution and future stop times can change too. See the actual
[return work](cycles/README.md) before interpreting a saving.
