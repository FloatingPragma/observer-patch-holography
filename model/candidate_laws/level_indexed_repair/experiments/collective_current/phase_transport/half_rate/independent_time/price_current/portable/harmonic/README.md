# One rhythm can be another signal's second harmonic

**2a · OW-03 and OW-30 diagnostic.** On five free releases the difference of two squared currents alternates sign. On 54 other releases the difference of the currents themselves has exactly that correlation. A second detector resolves this ambiguity. Neither varying reading passes the positive transfer test for extracting an energy from decay.

[Purchases and preparations](../README.md) · [Calibrating the marks](../timing/README.md) · [Two signed currents](../../../JOINT_CURRENT.md) · [Check](read.py)

## Two measurements of the same payments

Use the same 96 untouched releases on each bounded Level 202 patch with both intake priorities. At U's intake ends from P5 through S10 compare the 24 books giving currents $A,B$. Take

$$
r=A-B,\qquad s=A^2-B^2.
$$

The [two bills](../README.md) on copies give $g=12-m_5-m_6$. For each release weight the four starting marks P5 to S6 equally. This is a chosen average over recorded positions. Let $C_x(k)$ be the mean product of $x$ at a start and $k$ marks later. No mean is subtracted.

| $g$ | Openings | $C_r(0),\ldots,C_r(3)$ | $C_s(0),\ldots,C_s(3)$ |
|---:|---:|---|---|
| 0 | 37 | 0, 0, 0, 0 | 0, 0, 0, 0 |
| 1 | 5 | 1, 0, −1, 0 | 1, −1, 1, −1 |
| 2 | 54 | 1, −1, 1, −1 | 1, 1, 1, 1 |

Repeating the columns predicts lags 4 through 8 in every case. The later endpoints are all at P7 or beyond. This is a retrospective split of known data. Both raw currents still repeat four marks later at P11 and S11. At P12 the pair fails on 28 openings and at S12 on 49 per panel.

For $g=1$ the signed difference needs four marks to repeat and the squared difference needs only two. For $g=2$ the signed difference needs two and the squared difference is constant. Both changing signed signals satisfy $r_{j+2}=2(1-g)r_{j+1}-r_j$. This oscillatory recurrence is equally compatible with a directed classical cycle. The [timed returns](../timing/README.md) translate marks to durations under their assumptions.

## What a pair of readings reveals

For either scalar the empirical distribution of eight consecutive values survives a shift by one mark and reversal of the words. The pair also passes the shift test. On the five quarter-turn releases it fails reversal, even though **both cross correlations vanish at every tested lag**. In fact the observer can determine which adjacent mark comes next from a product of three readings. At every interior position on these five releases,

$$
s_j r_j r_{j+1}=-1,\qquad s_j r_j r_{j-1}=+1.
$$

The two detectors use the same payments. This tests the orientation of the recorded sequence, with both readings left unchanged under reversal. It compares no independently reversed physical launch and establishes no quantum interference.

## How far from a positive transfer?

A fixed real scalar with a positive self-adjoint contraction as its one-step transfer has $C(k)=\langle v,T^k v\rangle$. Site reflection requires $C(0)C(2)\ge C(1)^2$ by Cauchy–Schwarz. Bond reflection requires $C(1)\ge0$. For $g=1$, $r$ fails the first and $s$ fails the second. For $g=2$, $r$ fails the second. The constant $s$ then contains no decay.

**A bound for any single fixed scalar of these repeating pairs.** In one release let its four values have mean $\mu$ and variance $V$. With the four origins equally weighted,

$$
C(0)=C(4)=\mu^2+V,\qquad \sum_{k=0}^3 C(k)=4\mu^2 .
$$

At least one intermediate lag has $C(k)\le\mu^2-V/3$. A positive contraction gives nonincreasing correlations. Its largest absolute error over lags 0 through 4 must therefore be at least **$2V/3$**, even allowing error at lag zero. This is sharp. The periodic word $(3,-1,-1,-1)$ has correlations $(3,-1,-1,-1,3)$ and the constant prediction 1 attains error 2.

Pooling all 96 openings equally gives $96 C_r=(59,-54,49,-54,59)$ through lag four. The rise from lag one to four forces error at least **$113/192$** in the original units. The constant $5/192$ attains that error through lag eight. This last fit need not reproduce the measured variance.

The exclusion concerns the specified stationary averaging and one fixed nonnegative transfer per mark. Other sampling rules, time reversal actions and dynamics can give different answers. The [positive result on two funded copies](../../../../../../lattice_comparison/README.md) uses a different experiment and a preparation index. We extract no particle spectrum here.

Run `python3 -IBS read.py` here after the [purchase check](../check.py).
