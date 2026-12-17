# Does loading change the rate of a material clock?

**2a · H and Y can each rule out a pure clock change.** The probability
of still waiting for a neutral changes when both source programs are
loaded. With a one-appointment handicap the order of the two waiting
probabilities reverses **twice**. No constant change in tick spacing
and starting delay can do this, even allowing each detector its own
unknown waiting curve. The tail also has a source-independent decay
exponent. This tests the use of this probe as a clock.

**2b · Physical limit.** These are two questions at one interacting
station, on separate copies. Assigning them to distinct areal radii
would need independent evidence. A clock change accompanied by a
change of probe response is still possible.

## Same offers, longer waits

Use the [registered ten-home station](../../research/holography/common/settled/stationprobe/README.md)
on World fork 204, Level 202 job `20261216-v5-r13952-02`, shot 0.
The [receipt](material_rate.json) gives the manifest and 111-home
extract digests. Add 1600534000 to the suffixes in DBACXZUTHY order.
The archive supplies the initial stock and contact priorities. The
ten-home enrollment and repeated checks are supplied. These simulated
follow-ups condition on successful stock preparation and encoding.
Retry before launch, then retain **all** attempts.

Choose the centre or plus 54-visit delivery equally. Conditional active
probabilities are $(1/2+s,1/2+s)$ for loading and $(1/2+s,1/2-s)$
for transfer. Use $s=\pm1/16$. Within each program choose the two
active differences DB and AC equally on activation, and the even XZ
blank otherwise. Keep both complementary exposures. The delivered
transport and exposure price above the electric term in units of
$\pi/4$ is $12+14s$ for loading and 12 for transfer. The H neutral
takes one HY split in every arm. The probe interacts with the source,
so equal delivered price need not extend through interrogation.

At each HY appointment after launch ask **only H** (556), or on a
fresh bank **only Y** (559), whether its seat is occupied. Neither
gets a source label. Stop at the first hit or after 23 misses. Each
period has the layers UT/BA, CU/TH/BD, CX/HY, XZ/AC. The last layer
commutes with the local check. Only the repeated local appointments
count time here. There is no identification of which neutral arrived.

## Three comparisons suffice

Let $S_s(n)$ be the fraction of all starts with no hit through $n$.
Test $D(n)=S_{+1/16}(n)-S_{-1/16}(n+1)$. Entries below are observed
$1000D$ on independent sign banks with $2^{30}$ completed starts each.
The [replay](material_rate.py) draws aggregate first-hit counts.
The stops were selected from the calculated laws before sampling.
A simultaneous Hoeffding allowance over all $8\cdot23$ survival rates
is .000096 each at failure probability below $10^{-6}$. Thus errors
of .192 on the displayed scale cover even the middle Y contrast.

| Observer and change | 16 | 19 | 22 |
|---|---:|---:|---:|
| H loading | 1.118 | −1.180 | 2.074 |
| Y loading | 3.394 | −.353 | .548 |
| H transfer | 5.886 | 2.859 | 4.461 |
| Y transfer | 8.739 | 4.286 | 4.168 |

Suppose $S_s(n)=G(b_s+k_s n)$ with a common nonincreasing calibration
$G$ for that observer and $k_s>0$. A positive $D$ forces
$b_++k_+n < b_-+k_-(n+1)$. If this holds at 16 and 22, averaging forces
it at 19, contradicting the negative $D$ there. Transfer passes this
necessary sign check only. With TH disconnected the source has **no**
effect. The launch and first return together swap H to Y. Y hits
immediately and H survival is $2^{1-n}$ for $n\ge1$.

## Can a lasting rate emerge after the transient?

For any fixed instrument blind to the initial lottery and any history
event $B$, the six choice probabilities relative to reference are
$1\pm 2s$. Hence
$$
 (1-2|s|)P_0(B)\le P_s(B)\le (1+2|s|)P_0(B).
$$
This covers arbitrarily many checks on one launch, including survival.
It does not cover fresh source draws on each check. At these signs
$|\log(S_+(n)/S_-(n))|\le\log(9/7)$ at every age.

The same argument bounds calibration error. If each active probability
is off by at most $e$, with conditional delivery and equal program
weights unchanged, $D(n)$ moves by at most
$2e[S_0(n)+S_0(n+1)]$. All signs survive $e=.0009$ in addition to the
sampling allowance. This is a tolerance, not an observed setting error.

Here $\gamma_s=\lim_{n\to\infty}-\log S_s(n)/n$ exists and is strictly
positive and finite. After the first miss let $A$ be the complete
one-period turn compressed to the 36 placements with the detector
empty. In the [release law](../../SPEC.md#release-and-detection) the
electric action is a common $7/108$ per layer. Each neutral exchange
acts as $[(1-i)I+(1+i)\,\mathrm{Swap}]/2$ after removing that phase.
The [independent integer test](test_material_rate.py) checks every
delivery column, all twelve contrast signs with magnitude above
$1/3000$, and
$$
 .6040<\|A_H^{64}\|_F^2<.6042,\qquad
 .9020<\|A_Y^{64}\|_F^2<.9022 .
$$
Both compressions are invertible. For Y only HY touches the detector
and the compressed factor has nonzero diagonal. For H put the TH and
HY turns consecutively by commuting disjoint turns. On empty H their
compression has a nonzero stay diagonal and only a possible T to Y
transfer, so is triangular. All remaining factors preserve the miss
space unitarily.

Thus all eigenvalues have modulus strictly between zero and one.
For any nonzero first-miss column the norm of its iterates has
$n$th root tending to the largest participating modulus, by Jordan
form and equivalence of norms. Survival sums their squared norms
with positive weights. Its exponent is finite, positive and, by the
lottery bound, **identical for all** $|s|<1/2$. Even if a common
waiting curve holds from some age on with argument $k_s n+o(n)$,
a positive finite exponent would scale with $k_s$. Bracket each time
between reference counts $(k_s/k_0\pm\delta)n$ and send $\delta$ to
zero. A permanent relative speed change cannot arise this way.

## Conditional exterior check

Taking each decay rate as a proper tick standard with fixed gain and
matching HY appointments would give zero log-ratio slope. At the
[hypothetical areal stations](exterior_clocks.md) $3/4,7/8$ the
predicted slope is $-64M/35+W(7/8)-W(3/4)$. A positive exterior
loading cannot agree at constant $W$, even with the [station grid
and sampling correction](../row_26/STATION_RATIO.md) if its
$[.97629,1.01795]$ interval is adopted for $M$. A compensating
positive pressure integral could agree. The zero-total transfer alone
would miss the discrepancy. No radius, pressure or proper tick
standard was established here. The finite sign test already detects
a direct material response beyond a pure retiming.

From RER run

```sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_27
.venv/bin/python -B -Werror -m "$p.material_rate"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_material_rate"
```
