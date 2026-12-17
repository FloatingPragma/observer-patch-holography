# Can a common duration absorb the delivery price?

**2a · Same output, different cost.** On v5 World fork 204 compare the
[stopped odd readings](route_price.json) on two versions of the same
delivery. They have identical counts on every link. If the whole
exchange price sources the same nonzero geometric response, the
durations required by that interpretation differ by a factor **above
32** at the stated sampling precision. The exact second contrast is
zero, so no positive finite duration works for that version.

Use the [eight homes, supplies and stops](ROUTE_PRICE.md) of Level 202
job 20261216-v5-r13952-02, shot 0. These are simulated follow-ups on
fresh matched copies. Change the probability of activity, choosing DB
and AC differences equally when active, otherwise the XZ sum. Keep
each route fixed. Let $k=\pi/4$. A visit costs twice its odd probability
in units of $k$, counting misses. The common electric term cancels.
Take the mean active price minus blank, including both exposures, and
divide by $2k$ to get $c$. The [integer test](test_exposure_duration.py)
replays every terminal column up to common phase.

| Transport before the two exposures | Active and blank prices including exposures, in $k$ | $c$ |
|---|---:|---:|
| Original 54 visits | 19, 5 | 7 |
| 82 visits, flat transport | 21, 19 | 1 |
| 82 visits, flat total | 19, 19 | 0 |

Four-turn insertions restore the signal. Thus any unchanged reader
acting only on the delivered signal and an independent apparatus has
the same probabilities across these schedules. This includes the
[material waits](../row_27/material_rate.md) on the same mixture. The
price table is for the classical letters. Route histories, encoding,
retries and controller or readout work are outside the comparison.

## Conditional duration test

**2b · Proposed units.** Suppose a receiving setting with weight $w$
and lapse $s>0$ has nonzero active derivative $q$ per accepted report.
Assume the angular response $h=4s q$ extends to an isotropic
spatial log-length variation with $a^2 J=24h$, where $J$ is the normal
Einstein response. Grant volume weight $V=a^3\pi^2 w/(4s^2)$, coupling
$G\ln2=2\pi a^2$ and duration $s\tau\Delta$ with
$\Delta=2\pi a(2k/\ln2)$. The [modular comparison](../../research/holography/common/settled/scatter/Modular.lean)
fixes the ratio $2k/\ln2$ on the letters. Its conversion to proper
duration is a hypothesis.

If the price is local to this setting and exhaustive, then
$\delta\rho V s\tau\Delta=2kcw q$. Substitution gives
$a^2 8\pi G\delta\rho=32scq/(\pi\tau)$. Equating this to $96sq$
requires **$3\pi\tau=c$**. For exposure alone $c=1$. Including the
original transport gives $\tau=7/(3\pi)$.
If the proposed source uses an earlier profile $F$ and acceptance
gives $q=F/28$, the required duration for that earlier price is
$28c/(3\pi)$ in the same units. This uses the action priced before acceptance.

More generally a fixed fraction $b$ of the delivery contrast plus
the exposures gives $c=1+b(c_{\rm table}-1)$. A common positive
duration at fixed response on the two 82-visit programs forces **$b=0$**, even with an
additional common price slope. It cannot separate that extra common
slope from a change of duration. This subtraction needs no absolute
coupling.

**Held clock test.** For the full price the published simultaneous
allowance .03051 per price gives .06102 per contrast in $k$ units.
Divide the observed contrasts and their errors by $6\pi$. On either
route the first extended program requires $.1027<\tau<.1096$ and the
second $\tau<.00318$ at joint sampling failure below $10^{-8}$.
An independent clock placing their duration ratio at or below 32
therefore rules out this account if the common response and other
premises hold. No clock equality follows from the visit counts.
A response sensitive to transport history, an extra varying
payment or a different ruler could change the prediction.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_26
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_exposure_duration"
~~~
