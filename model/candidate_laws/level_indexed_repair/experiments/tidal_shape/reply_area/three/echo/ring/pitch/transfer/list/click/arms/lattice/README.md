# Two weightings agree on each period sequence and disagree on the pair

**2a and 2b · Bounded Level 202, seed 1486.** On the [two-sponsored ring](../README.md), observers 19 and 40 can each switch between return periods two and four while the other keeps its period. Both periods are read from the payments each observer receives on its own turns. With two specified ways to choose the switches, **every period sequence at either station alone has the same probability**. Compare both books and the probability of two switches in the same interval is zero in one experiment and 1/32 in the other.

Both of these joint period processes are stationary and reflection positive. For periods sampled every 128 turns only the second admits a stationary reversible continuous Markov model with instantaneous readings. The intermediate windows exclude that interpretation for the full sequence in both cases. The choice between them comes from the laboratory's grant statistics. This limits what a positive transfer alone can establish about energy.

[Signed books](pairs.json.gz) · [Frozen panel](panel.py) · [Reader](check.py) · [Extension](extend.py)

## The forecast and the test

Each sponsor starts with 1,500 extra units and counts turns of three issues. In turns 25–44 and again every 128 turns, take the twenty bits recording a return before the next turn. Check five repeats of a four-bit pattern with two returns. The period is two for alternating returns and four otherwise. Let $X$ at 19 and $Y$ at 40 be +1 for period four and −1 for period two. The observers match the ordinal of the test window. This comparison supplies no conversion between the durations of their turns.

The [previous table](../check.py) suggested four openings. Each gives six extra units, one per named recipient including repeats. The two left columns list the openings and the three right columns list the commands. We cross every opening with every command sequence.

| Opening | Initial periods at 19, 40 | Command | First pair | Second pair |
|---|---|---|---|---|
| 8 21 21 23 23 3 | 4, 4 | Hold | 8 23 | 8 23 |
| 21 38 23 3 3 3 | 2, 4 | Switch 19 | 8 21 | 8 3 |
| 21 23 23 23 10 3 | 4, 2 | Switch 40 | 21 10 | 21 10 |
| 21 21 21 38 23 3 | 2, 2 | Switch both | 21 38 | 8 23 |

For pair number $j=1,\ldots,6$ give each named recipient one unit at the end of its first receipt group reaching $48j$ receipts. At 8 and 23 use $64j$ receipts from the local sponsor alone. Each command costs four units. No decision depends on a future receipt. A laboratory supplies these instructions before release.

The openings have [accounts](../README.md) $(a,h)=(3,0),(3,5),(7,0),(7,5)$. The four commands add $(0,0),(0,5),(4,0),(4,5)$ respectively, modulo 8 and 10. Each destination here has one cycle up to rotation in the earlier enumeration. This suggested how to switch periods. The test was whether actual local triggers put all four measurements in the predicted cycles, including after mixed commands.

**All 2,048 pairs agreed.** We fixed the opening and transition predictions before collecting the new books. The joined return histories through successive sample windows number 4, 16, 64 and 256. The two priorities give identical sponsor books for the same instructions. The 512 native runs cover four openings, all 64 three-command words and two receipt priorities. Both service traversals give identical books at each priority. The forecast for another observer also held. At 8, the arrival from 3 follows that from 21 by three intakes modulo four exactly when 40's period is four. The offset is one otherwise. At 23 the corresponding offset from 38 to 10 is reversed. These signed offsets are separate checks. The following reversal concerns only the two periods.

## One comparison that separates the preparations

Weight the four openings equally. Choose each command independently across intervals with the following counts in table order. These are exact reweightings of a complete panel. No chance of a grant was inferred from the repair.

| Choice | Counts | $E[X_0 X_1]$ | $E[Y_0 Y_1]$ | $E[(XY)_0(XY)_1]$ |
|---|---|---:|---:|---:|
| At most one switch | 5, 2, 1, 0 out of 8 | 1/2 | 3/4 | 1/4 |
| Independent switch probabilities | 21, 7, 3, 1 out of 32 | 1/2 | 3/4 | 3/8 |

In both choices each sign starts fair and switches independently of its past with probability 1/4 at 19 and 1/8 at 40. This fixes each station's full period-word law. Neither sign determines the other. In the first choice the two changes are mutually exclusive. The separate switch rates alone allow any simultaneous rate from zero to 1/8. Each command is a laboratory recipe. The statistical independence in the second weighting does not establish two independent physical sources.

**What 19 can already tell.** Retain the positions of the returns on turns 153–156. The word 1010 has probability 3/8 in the first weighting and 25/64 in the second. Equality concerns the periods alone. Match the same window numbers when comparing switches. Pairing one station's switch with the other's in an adjacent interval gives product moment 3/8 for either weighting.

Write $T$ for the transition matrix on the four period pairs. Its entry from $u$ to $v$ is the weight of the unique command changing $u$ to $v$. Each command undoes itself on these readings. Thus $T$ is symmetric and preserves the uniform distribution. The four orthonormal functions $1,X,Y,XY$ diagonalize $T$ with eigenvalues one and the three entries above. For any one of them with eigenvalue $r$, lag $d$ gives $r^d$. For instance the first choice predicts $1/16$ for the product at lag two. The checker measures all auto- and cross-moments through lag three from the book sequences.

Reverse the order of sampled windows, leaving both periods unchanged. Reversing a recurring pattern preserves its least period. For an arbitrary function of the future word let $f$ be its conditional mean given the nearest sampled pair. Its reflected inner product is $\|f\|^2$ across a site and $\langle f,Tf\rangle$ across a gap, by the Markov property and reversibility. Both are nonnegative. This proves both reflection tests for all period words within the protocol. It does not reverse the work done by the sponsors.

**Control that fails.** Reweight the same panel by 2, 3, 3, 0 out of 8. Each individual period process still passes both reflection tests, with nonconstant eigenvalue 1/4. The joint process is reversible, yet the gap reflection of $XY$ has expectation $-1/2$. Comparing the two stations adds an inequality that neither can test alone.

### A sharp half-interval test

Suppose the pair is a function of the instantaneous state of a stationary reversible continuous-time Markov process, possibly with hidden variables. Use equal intervals and write $S$ for its one-interval operator and $P$ for conditioning on the observed pair. The measured lag-one and lag-two matrices require $PSP=T$ and $PS^2P=T^2$ on pair functions. By self-adjointness their difference $PS(I-P)SP$ forces $(I-P)SP=0$. Hence the pair subspace is invariant. The half-interval operator is the positive square root of $S$ and restricts to $\sqrt T$ there.

For the first choice its entry from a pair to its opposite is

$$
\frac{1-\sqrt{1/2}-\sqrt{3/4}+1/2}{4}<0.
$$

A Markov operator cannot send a nonnegative indicator to this negative value. For the second choice two independent symmetric continuous-time flips with rates $\log(2)/2$ and $\log(4/3)/2$ per sample interval realize the entire period process. The first exclusion concerns instantaneous readings in this proposed representation. Our physical readers use windows. Interval-dependent, driven and nonreversible models remain possible, and the displayed discrete Markov chains already suffice.

**The intervening records test this extension.** Also read the windows 64 turns after each of the first three samples. At 19 the probabilities of a period change in the two successive halves are 3/32 and 11/32 with the first weighting, 13/128 and 37/128 with the second. Each pair repeats three times. Equal durations and a stationary reading would give equal probabilities. Thus even the successful fit to alternate windows fails on the intervening readings under the same equal-interval assumption.

A single undamped real harmonic with random phase and lag-one correlation $r$ would give $2r^2-1$ at lag two, different from every measured nonconstant $r^2$. This does not exclude mixtures of waves. Neither the decay constants nor their logarithms identify excitation energies. The smallest next comparison is to predict the joint switches from a separately measured drive on the same law, without choosing their joint frequencies.

## Reproduce

Run `python3 -IBS check.py --full` to verify the archived books and the finite proof. With the simulation dependencies, `python3 -IB acquire.py` repeats both service traversals and compares the new bytes to the archive. The archived windows cover three steps. [Longer finite panels](EXTENSION.md) use adjusted local thresholds and sufficient sponsor stock.
