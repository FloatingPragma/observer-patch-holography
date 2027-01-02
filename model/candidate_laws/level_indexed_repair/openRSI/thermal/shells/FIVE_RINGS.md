# How many frequencies can reproduce two three-sector records?

**2a and 2b · OW-03 and OW-27.** The observer at 5873 can predict two different sectors at stops where another release shows the same sector twice. At 6118, two returns to sector one separate three possible clocks. The [new paid reading](SECOND_DIAL.md) tests those alternatives.

[Plan fixed before acquisition](FIVE_RINGS_PLAN.md) · [Native experiment](acquire_five_rings.py) · [Opposite corners](five_rings.json.gz) · [Exact reader](five_rings.py) · [Weaker assumptions](RECIPROCAL_SECTORS.md)

## What the five loops add

Use bounded Level 202, opening 1477, placement zero, stock one, after joint clearance of 8192 each at 732 and 2124. Reproduce the [earlier echo experiment](../../../openwave/anchor_test/full_opening/exits/rhythm/second_choice/echoes/README.md), including its 130 centres and three loops. On each of five additional six-edge loops start at every corner with a grant of three. Top up the two successive relays on each arm on their first receipt. At the opposite corner read the new payers before its next issue.

| Funding | Starting cases | Observed payments |
|---|---:|---|
| Two extra at each relay | 30 | Both |
| Just enough to reach the next door | 30 | Both |
| Withhold a required final supplement where possible | 26 | One |

Both priorities and both service traversals give 344 trials. Reversing priority reverses the order of the paired receipts. Reversing traversal preserves the words. Run `python3 -IB acquire_five_rings.py` in the model environment to compare all four panels. The archive stores one traversal per priority. Run `python3 -IBS five_rings.py` for independent reconstruction from the next unused doors and all finite calculations below.

**Timing assumptions.** Give an outgoing group one effective date and the reversed-order replies one intake date, retaining their posting order. Assign each directed transfer a positive duration including forwarding waits, additive along paths and transferable between these purchases and the original single releases. The echo graph connects 203 contacts by equal round trips. Write the common round trip as $R$ and each directed duration as $R/2+a_{uv}$ with $a_{uv}=-a_{vu}$. Each equal pair of three-step arms cancels the oriented sum around its loop. Equal directed times are a feasible calibration.

Write $r_1,\ldots,r_5$ for the five oriented loops in the plan and $e$ for the third earlier loop. In the following table each entry counts inter-receipt paths whose net directed edge counts equal the indicated sum up to sign. The reader checks the signed edge counts, including coverage by the compared contacts. Each station is reached on 49 of the [520 single grants](COMMON_RATES.md). Exclude the grant from the receipts.

| Station | Balanced | $r_5$ | $r_1+r_2+r_3+r_4+e$ | $r_1+r_2+r_3+e$ |
|---|---:|---:|---:|---:|
| 5873 | 68 | 6 | 2 | 0 |
| 6118 | 37 | 0 | 2 | 1 |

Consequently **every one of the 116 gaps** takes half its payment count in units of R. This conditional calibration needs neither a scheduler time nor a common zero. It gives no separate measurement of waiting and propagation.

## A lower bound from certain outcomes

Start a free clock afresh at the first new receipt on each release, identically at a given station. Stop separate copies on each chosen receipt. A fixed detector must give credit modulo three without further information or intervening operations. The first credits are 99 and 70. These are hypotheses on a possible clock reading. The native counter itself advances at each receipt.

Let $U$ advance one R and put $v_j=U^j v_0$, $m_j=\langle v_0,v_j\rangle$, linear in the second slot. For a mixed preparation purify it and act on the clock alone. The orbit span has dimension equal to the number of distinct occupied sampled eigenphases, at most the number of occupied energies and the physical dimension. Purification adds no phases. At dates with different certain outcomes the vectors are orthogonal, so their **difference** gives a zero of $m$.

The reader selects small subsets of releases retrospectively, omitting 5632 throughout. There is just one possible exception $r$ among the first $D-1$ positive lags at each station.

| Observer | D | r | Additional witnessed zeros |
|---|---:|---:|---|
| 5873 | 55 | 37 | 74, 19, 56 |
| 6118 | 39 | 29 | 58, 19, 48 |

Because $2r>D$ the first D vectors have a Gram matrix made of singletons and disjoint pairs of overlap $\theta=m_r$. Since $m_{2r}=0$, projecting $v_r$ onto $v_0,v_{2r}$ gives $2|\theta|^2\le1$. The matrix has full rank D.

This bound tolerates error probability at most $1/160000$ per prescribed stop. For two different answers, split the inner product with the effect for the first answer and its complement. Cauchy–Schwarz gives overlap at most $\delta=2\sqrt{1/160000}=1/200$. The two-vector frame operator for $v_0,v_{2r}$ has norm at most $1+\delta$, so $|\theta|\le\sqrt{(1+\delta)/2}<0.71$. Every off-diagonal row sum is bounded by $0.71+(D-2)\delta<1$. This robustness concerns answers at fixed dates. Errors in the timing calibration require separate bounds.

## At the exact minimum

Suppose the answers are certain and the orbit span has dimension D. Expanding $v_D$ against the first D vectors gives

$$
v_D=c(v_0-\overline\theta v_r)+\theta v_{D-r}.
$$

Indeed $D-r$ is a singleton and the displayed vector has the required inner products at every index from 1 through $D-1$. Shift by $2r-D$ steps and take the overlap with $v_0$. The two terms multiplying c vanish at the witnessed lags $2r-D$ and $3r-D$. Thus $0=m_{2r}=\theta^2$. The first D vectors are orthonormal and $v_D=cv_0$ with $|c|=1$. This fixes the sampled ray period and equally weighted, equally spaced eigenphases up to a rotation. The continuous energies still admit aliases.

Conversely take the cyclic shift on D positions. It has a time-independent generator by Fourier diagonalization. Assign each visited residue its observed sector and complete unused labels arbitrarily. The reader checks consistency on all 25 distinct dates per station. At 6118 the dates 12 and 13 on 5401 predict the sectors **2 and 0** at dates 51 and 52 on 5632, since the difference is 39. Credits 71 and 72 confirm both. This is an archive check on data set aside from the dimension proof. The next sector at 53 was free in that calibration subset.

## Two comparisons at the same credits

At 6118 the first and fourth new receipts, credits 70 and 73, are separated by 39 R on 6114 and 53 R on 5632. At 5873 the second and fifth have the very same respective gaps. Different-sector pairs on other releases already force $m_{39}=m_{53}=0$ at 5873. At 6118 the sector records alone leave both open.

| Additional zero overlaps required at 6118 | Sharp minimum | Combined contrasts at the minimum |
|---|---:|---|
| Neither | 39 | 1, 0 |
| 39 | 53 | 0, 1 |
| 39 and 53 | 55 | 0, 0 |

For the last two rows repeat the proof with $r=29$ and the indicated D. The full sector archive supplies every required other zero and the reader verifies both cyclic constructions. At any dimension $m_{14}=0$ implies $|m_{39}|^2+|m_{53}|^2\le1$ by orthogonality of $v_{39}$ and $v_{53}$.

With a calibrated coherent comparison of the freely evolved clock against an unchanged copy, these moduli are normalized fringe contrasts. This is a possible application of the [OpenRSI visibility question](https://github.com/OpenRSI-Foundation/physics-commons/issues/15826). It requires the [interferometer assumptions](../../clock/VISIBILITY.md). The [paid question](SECOND_DIAL.md) gives a way to force the two zeros **if the same free clock has to answer it**. A response from the surrounding apparatus and a gravitational origin for a phase each require separate tests.
