# The electric contrast reverses while the two readings together keep the price

At the second local comparison, the arm that started with the larger electric
reading has almost completely exchanged places with the other arm. A second
measurement, the sign of the exchange, accounts for the difference. The sum
keeps the original extra price of **1/6 in the parent comparison's units**.
This measures a possible source for OW-26. The comparison supplies no response
of a distant observer's freely released probe.

[Raw rates](screening.json) · [Replay](screening.py) · [Checks](test_screening.py)
· [Registered v4 dynamics](../../SPEC.md) · [Parent placement](../../../reciprocal_seam/openwave/row_26/catalogue_source/transfer/support/static/NOTE.md)

## Which records are compared?

Use the recorded contacts from release `20261203-electric-seams-v1`, run
`level202-r7904`, footprint 79044661257994, blocks 1485 and 1486. The manifest
SHA-256 is `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
The v4 preparations and observations below are simulated follow-ups. The
acquisition supplies the contacts.

Add 1553752000 to each address below. In the low placement the two centres
hold lowers, each donor holds a colour 1, and 664 and 968 hold neutral uppers.
Other sites are vacant. In the high placement each colour moves out to its
receiver with its electric write.

| Centre | Donor → receiver |
|---|---|
| 916 | 919 → 917, 948 → 936, 1048 → 1051 |
| 924 | 913 → 1042, 918 → 1049, 927 → 926 |

The replay reconstructs the 61 faces and 39 neighbours, checks both charge
assignments by outward sums and checks the signed sum around every merged
face. The sharp low potential is −1 at the centres and zero elsewhere. High
subtracts another unit on the centres and donors. The outward electric value
is the potential here minus that at the other end. Only the six listed links
change, from 0 to −1 towards the receiver. The full sharp electric squares sum
to 6 and 12, respectively. Dividing by 36 recovers the parent prices 1/6 and
1/3.

Release **one connected pair per experiment**, keeping its exterior fixed.
The outward sum over the other contacts is +1 at the donor and zero at the
receiver in both arms. Use the pair's own count of matched comparisons from
release. Each stop uses fresh copies with no earlier measurement. The
receiver reports whether it holds the stock, and the two ends agree on the
electric square. On separate copies a calibrated sign comparison asks whether
the exchange, including the two field writes, is odd. Its probability is
$o=\|(I-S)v\|^2/4$. This requires a coherent sign port. Electric records
alone do not supply that comparison. All six experiments give identical
rates at the saved precision of one part in $10^{12}$.

## Why the two readings add

In order of low and high, the one-contact generator in radians per comparison is

$$
 H=\begin{pmatrix}g&-g\\-g&g+\chi\end{pmatrix},
 \qquad g=\pi/4,\quad \chi=1/108.
$$

Subtracting its scalar centre leaves a matrix whose square is
$w^2 I$, with $w^2=g^2+(\chi/2)^2$. Thus the probability of exchanging
the two placements after $n$ comparisons in either direction is
$P_n=(g\sin(nw)/w)^2$. The receiver rates are $P_n$ and $1-P_n$.
The mean generator is $\chi\langle E^2\rangle+2go$. It is conserved on
each arm because the same contact acts each time. The initial odd rates are
both 1/2. Subtract low from high to get

$$
 \Delta(\chi\langle E^2\rangle)=\chi(1-2P_n),\qquad
 \Delta o=\chi P_n/g,\qquad
 \Delta\langle H\rangle=\chi .
$$

The odd rates are also read directly at each stop. The table sums six
differences of means, with a factor of 3 converting radians into the parent
electric convention $E^2/36$. The v4 `Sector.work` conversion is 6 per
radian, giving **1/3** for this same six-pair contrast. Neither is an
absolute rest energy.

| Count | $P_n$ | Odd rate difference per pair | Electric part | Exchange part | Sum in parent units |
|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 0 | 0.166666667 | 0 | 1/6 |
| 1 | 0.499996272 | 0.005894584 | 0.000001243 | 0.166665424 | 1/6 |
| 2 | 0.999965254 | 0.011788845 | −0.166655085 | 0.333321751 | 1/6 |

## Calibration and limits

On 919 → 917 release an upper 4 against a vacancy with zero field. The
receiver sees the upper with probabilities 1/2 and 1 after one and two counts
when it starts at 919. On the supplied short branch $0<g<\pi/2$, the first
rate fixes $g$ by the inverse sine of its square root. The first charged stop
then yields $\chi=g\Delta o/P_1$. These two calibrations predict
$P_2=4P_1\cos^2 w$ and the second odd difference without fitting either.
The neutral and charged releases use different exterior preparations.

For a second control start with electric values +1 and 0 instead of 0 and −1
on that contact. The common exterior sums become 0 and +1. Interchanging the
diagonal prices leaves every receiver occupancy unchanged and reverses both
price differences. This local boundary control changes the source. The
sharp field assumption matters even when the observed motion agrees.

With fixed registered coefficients and absolute errors at most $\epsilon$ on
each raw rate, either high minus low rate has error at most $2\epsilon$.
The total in parent units has error at most $18(2\chi+4g)\epsilon$.
At $\epsilon=10^{-6}$ the tiny first electric contrast of about
$7.46\times10^{-6}$ per pair and its later reversal both resolve. These
are precision requirements, not finite sample counts.

The procedure holds spectators fixed and uses no concurrent transverse face
update. It establishes an additive comparison of six independent releases.
It leaves open conservation for a larger live network, a moving common
background, the work of the apparatus, a measured coupling to area or
curvature, and a prediction for acceleration or a transmitted clock signal.
The neutral calibration gives no comparison between distant clocks.

Run in RER with the project Python.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
python -B -W error -m "$p.screening"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/row_26/test_screening.py
~~~
