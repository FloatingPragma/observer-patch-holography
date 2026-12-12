# Two local phase gains on the same static source

**The stationary field price doubles from $1/6$ to $1/3$. Each contact still measures a phase gain of $1/108$.** The raw phase difference changes because the endpoint charges available to the clock have changed. Raising the gain at one contact by $1/1024$ of its original value is detectable in the simulated records.

[Stationary preparation and exterior checks](../../../../../row_26/catalogue_source/transfer/support/static/read.py) · [Native faces](../../../../../row_26/catalogue_source/transfer/support/NOTE.md) · [Replay](read.py) · [Banks](readings.json) · [Independent gate integrations](test_gain.py) · [Lean](Gain.lean)

## Two signs and one local comparison

Use the same two lower stocks at **916 and 924** as the static work test on footprint **79044661257994**. Add 1553752000 to short addresses. Release **20261203-electric-seams-v1**, level202-r7904, blocks 1485 and 1486, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. These are simulated follow-ups. Leave uppers at 664 and 968. The lower-price preparation has colours at 919, 948, 1048, 913, 918 and 927 and vacancies elsewhere. For the higher price move the six colours respectively to 917, 936, 1051, 1042, 1049 and 926 by parked full exchanges. The measured electric sums and charge inventory determine the two stationary gradients under the preparation hypothesis. The replay checks the two centres, upper stocks, exact swap list and work against the [source receipt](../../../../../row_26/catalogue_source/transfer/support/static/readings.json). Preparation of the first stationary gradient is supplied.

The left clock compares **916 toward 1048**, the right **924 toward 918**. Both see stationary electric mean $-1$ in both preparations. On the lower-price arm the order exchange writes $q=4$ at each clock. On the higher-price arm it writes $q=3$. Verify $q$ separately by stock comparisons or full exchanges. The source is weighed before adding any meter work.

1. With the field parked, send one signed turn on the ten-edge perimeter of faces 27 and 58. The adjacent 1048 and 1051 stocks have charge difference one in magnitude on both preparations. Exchange them, then exchange back the long way, undoing the approach swaps after the last swap. The [replay](read.py) checks all eighteen exchanges in either order. Choose the sign by the initial stock ordering. Every tag returns. The mean added quadratic price is $10/36$ for either sign on either preparation, charged to the calibration. The two contacts both receive $+1$ or both $-1$ in their stated directions.
2. Split both exchange orders once by the [two-hand protocol](../clock/NOTE.md). After one free comparison on the continuing c6 records under c3, measure the two dressed order parities. Use both X readings on one bank, both Y readings on another, for each turn sign. The two contact operations commute. Use their separate marginal frequencies and retain every outcome. There is no need to assume statistical independence of the two clocks.
3. Construct $Z^\pm=(2p_X^\pm-1)+i(2p_Y^\pm-1)$. Read $\gamma=-\arg(Z^+/Z^-)/(4q)$ per contact on the branch $|4q\gamma|<\pi$. This takes four joint settings per preparation. Each station reads its own phase in one interval.

## Why the exterior drops out

For local electric factor $\exp(-i\gamma E^2)$ the exchanged branch pays the extra phase $-\gamma[(E+w+q)^2-(E+w)^2]$, with $w=\pm1$. The magnetic factor commutes with the write and cancels in the one-count overlap. A second split on a disjoint contact has no cross term. Consequently
$$
 Z^\pm=e^{-i\gamma(q^2\pm2q)}\ \langle e^{-2i\gamma qE}\rangle,\qquad
 Z^+/Z^-=e^{-4i\gamma q}.
$$
Any common analyser phase or extra fixed endpoint price cancels too. The ratio requires identical pre-turn statistics on the two signs, a pure translation, and nonzero visibility. It does not require a centred electric distribution or an exterior reconstruction. Nonlocal electric couplings, different incident noise by sign or longer propagation need separate tests. This local calibration avoids charging the gain to an entire detour through other contacts.

| Static price | Raw phase difference, both clocks | Recovered right to left gain ratio |
|---|---:|---:|
| $1/6$ | $-4/27$ | 0.999999995 |
| $1/3$ | $-1/9$ | 0.999999981 |

The sensitivity control changes **only** the right electric coefficient after preparation, by the factor $1025/1024$, for that interval. The right phase difference shifts by $-1/9216$ radian, the left banks stay identical and the recovered ratio is 1.000976564. The clock sign test uses no fitted source coupling.

**Visibility and precision.** The printed probabilities use the displaced Gaussian c5 blank on exactly the retained 61 faces. They are numerical controls, with no claim that this is the actual exterior covariance. On a completion with the [registered c5 spectrum](../../../../../row_26/catalogue_source/stress/total/retained/ledger/pump/restriction/NOTE.md), $0\le K\le12I$ implies electric variance at most $9\sqrt{18}$. Hence the visibility $\exp(-2\gamma^2 q^2\operatorname{Var}E)$ exceeds 0.89 even at the injected gain. For other blanks check visibility directly. The tests include asymmetric noise and a rejected zero-visibility input. An error $e$ per marginal probability costs at most $\arcsin(2\sqrt2 e/0.89)$ per phase on this branch. Four such errors at $e=8\times10^{-6}$ are below the injected shift. The saved probabilities use billionth rounding. No shot bank was acquired.

**What the phase measures.** Write $\gamma=h\beta$, with elapsed interval $h$ in some clock unit and local quadratic energy coefficient $\beta$. The [declared convention](../../../../../../SPEC.md#declared-construction) gives $h=1/3$ and $\beta=1/36$. The entire experiment is identical for $(ch,\beta/c)$, and multiplying either factor alone by $c$ gives identical changes. The experiment therefore measures action per observer record. A proper-time ratio needs an independent comparison of the two energy standards. The turn is a parked calibration write and supplies no ray travel time or bearing.

From RER with the release mounted, or omit the Collider switch for the pinned records

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.transfer.gain
d=$(printf %s "$m" | tr . /)
python3 -B -W error -m "$m.read" --collider ../large-defect-collider --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/Gain.lean")
~~~
