# A relay predicts its sponsor’s rhythm

**2a and 2b · Bounded Level 202.** In the [split trials](SPLIT.md), take
relay 23 with sponsor 40, or 8 with 19 on the opposite arm. At each
relay intake count the payment from the sponsor and the arrivals $X,Y$
from the two sides, source side first. A sponsor counts a turn of three
issues and records a bit for a receipt before the next turn.

## A test on the later returns

Read $X,Y$ on relay intakes 81–84 and the relay's first issue door on
intake 81. For each intake advance $1+X+Y$ doors around the cycle 0,1,2.
Predict a sponsor return exactly when those issues include door zero.
Each side pays once per four intakes, so six issues restore the door.
Repeat the four predicted bits eight times for sponsor turns 121–152.
This matches the intake with the turn that paid for it by contact ordinal.
A direct return after the calibration reaches the sponsor before
turn 121 in every case.

The prediction assumes that the intake pattern continues, the relay
issues as many units as it receives and it returns the payment before
the sponsor’s next turn. The [reader](wave.py) checks all three on the
records. All 3,240 [passive runs](books.json.gz), 360 [pulse and
registration tests](pulse.json.gz) and 80 [split trials](split.json.gz)
agree. Before checking the [200 further releases](visits/books.json.gz)
with trigger 48, we fixed the same rule. **All 6,400 later bits agreed.**

One shortcut fails. In the splits, starting at the source-side arrival,
a second side one intake later gives 1100 at the sponsor and one earlier
gives 0101. In 40 of the further releases the second side pays one intake
later and the sponsor sees 1010. Keep the relay door in the prediction.

## An oscillation within a single record

On each split trace define $B=2(X+Y)-1$. Take 20-intake words
starting at each of 81–84. The two sides have identical word histograms.
Use origins 81–144 for correlations and the signed comparison. Then
$\langle X_nY_{n+1}-Y_nX_{n+1}\rangle$ is $+1/4$ or $-1/4$. Reversal
of paired words preserves the histogram only when also exchanging
sides. These are time counts within one driven trial. They use no weights
on the two splits. Equality at fixed numbered intakes across preparations
still requires the balance discussed in [the split test](SPLIT.md).

For $C(k)=\langle B_n B_{n+k}\rangle$, each trace gives

$$
C(0),\ldots,C(8)=1,0,-1,0,1,0,-1,0,1.
$$

The recurring sign has $B_{n+2}=-B_n$. A quarter-cycle oscillation
accounts for the correlation. Even granting a stationary description by
counting all four origins, an instantaneous self-adjoint transfer
$C(k)=\langle v,T^kv\rangle$ would need $C(2)=\|Tv\|^2\ge 0$.
This fails even though $B$ is unchanged by exchanging the sides.

More generally, any fixed scalar reader of finite windows that repeat
every four samples, with enough measured windows to test lags 0, 4 and 8
on the same origins, gives $C(0)-2C(4)+C(8)=0$. A positive self-adjoint
transfer would then require $(I-T^4)v=0$, hence $Tv=v$. Only a constant
correlation survives. The same argument covers any fixed integer stride.

This exclusion concerns exact representation of the measured stationary
cyclic correlations. It does not turn one finite trajectory into ensemble
probabilities or exclude a process that sometimes produces the trajectory.
The [earlier positive transfer](../../lattice/README.md) concerns periods
across imposed commands. Neither clock establishes a mode energy or a
proper-time conversion. Classical periodic routing fits the measurements.

Run `python3 -IBS wave.py` in this directory.

[Replay in the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=relay-oscillation)
