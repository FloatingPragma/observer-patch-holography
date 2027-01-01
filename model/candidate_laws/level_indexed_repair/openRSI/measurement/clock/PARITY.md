# One bit identifies the dates. Another can change the calibration

**2a and 2b · bounded Level 202.** For each of the [eight live admissions]( ../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/live/README.md#choose-now-compare-later) U and V can reconstruct which group F selected and what code F read. Each sends just one bit to the other on a completed release. Neither the late grant group nor the setting needs to be sent. A downstream recipient of the selected comparisons has a different question. There even one extra bit from U's own clock suffices to give a classical description for all five pairs of preparations on each completed release, with **identical distributions for all publicly equal mixtures**.

## Which dates can the payees agree on?

At F 663005 take U 662994 and V 663006. At F 1727667 take U 1727676 and V 1728332. They count their own issue triples. A one between successive triples means F paid. F matches those groups on its P receipts. Restrict the calibration to groups 37 through 104. Earlier grants can interrupt the regular pattern before this interval.

Let $x$ be U's last omission before the exceptional gap between successive omissions, and $a$ the corresponding number at V. The gap lengths are $7-\ell$ and $4+\ell$ for lag $\ell=1$ or 2. Either reader knows the lag. The [eight recurrent cases](EXPOSURE.md#the-gap-test) of one isolated late grant at F give the following table. Here $t_*$ is the first **admitted** 7 on F's counting of groups. The admission uses the check on U at the first candidate 7.

| Lag | $a-x$ | Cases | First candidate skipped? | $t_*$ |
|---|---:|---:|---|---:|
| 1 | 2 | 2 | no | $x+5$ |
| 1 | −2 | 2 | no | $x+6$ |
| 2 | 1 | 3 | no | $x+5$ |
| 2 | −3 | 1 | yes | $x+6$ |

For a finite proof [enumerate the eight cases](parity.py) by advancing the two excesses and door positions through a single extra payment. In the last case the code sequence begins 7,6,2,1,5,7. The check skips the first 7 only. Recording an earlier 7 alone would lose five groups in the prediction.

Each sends $\lfloor n/4\rfloor\bmod 2$ for its own gap start $n$. With $x$ known, the two candidates for $a$ differ by four. The other parity selects exactly one. The argument in reverse is identical. On either book, all other omissions in this interval are four apart. This recovers **both** streams, the initial moving cycles and the stopped dates on either book. In particular the moving code at index $j$ is entry $(j+\ell-1-x)\bmod4$ of $(6,2,1,5)$ starting at zero. For each setting take the prescribed moving dates and continue from $t_*$ every three groups until balanced. The readers can compute the lists for **every** setting. Learning which list was used is separate.

[Replay](parity.py) checks all 256 completed releases, 32 free controls and [six further releases](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/live/WITNESS.md#can-one-recipient-read-both-payments). The controls have no exceptional gap in the interval and never complete. The three adjacent commands at each placement give the following messages in order U,V.

| F | first | second | third |
|---|---|---|---|
| 663005 | 11 | 01 | 00 |
| 1727667 | 00 | 10 | 11 |

The [U,F registration](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/live/WITNESS.md#can-one-recipient-read-both-payments) leaves U's entire ordinary word and all its F marks equal in the last two cases, although U must use different dates. This proves one incoming bit is necessary in the worst case for U with those data. The first two commands agree on V's ordinary book, testing the converse when only that book is available. The comparisons are after delivery. There is no assumption that the answers can be sent in time to choose a date live.

## Does the parity itself disclose anything?

For the three settings Z,L,R and their complements, take a **fixed common mixture** of releases, independent of the selected preparation. Report $b=U(t-1)$ and one sign as in [the live test](PENDING.md#a-second-test-that-survives-a-different-delayed-question), including the option of agreement with $U(j+4)$. Let an extra label identify any grouping of releases. For each label of positive weight let $p$ be the conditional fraction that skipped the first 7.

* If $p$ is constant across labels, the three fair-sign centers still have bit-zero counts $(2,1+p,2+p)$ per eight in every class. The same equality of centers and [discrepancy of at least 1/16](PENDING.md#a-second-test-that-survives-a-different-delayed-question) hold.
* If two fractions differ, the three pair totals are identifiable. Indeed, for totals $z,l,r$ the conditional bit-zero count is $2z+(1+p)l+(2+p)r$. Its slope gives $l+r$ and its intercept gives $2-l$. The immediate and delayed questions determine the three signed differences by [the previous inversion](PENDING.md#when-can-two-raw-payments-restore-a-calibration). A classical diagonal calibration follows.

Thus on a common blend of all three commands at either placement either parity alone suffices if all three probabilities are positive. On the equal blend of `01leaf` and `07four` at F 663005, the messages are 10 and 00. Giving U's parity suffices, giving only V's does not. On an individual opening either message is constant. The effect depends on the recipient and the preparation.

## One local clock question suffices even with five settings

Give the recipient both raw bits $b=U(t-1)$ and $c=U(j+4)$ and one scored sign, with all five immediate columns and the later U question available. The sign can be reversed by complementing a preparation, on exactly the same dates. No label naming a preparation is sent. Add the bit

$$
 H=[t>60\ \text{or}\ U(t-2)=0].
$$

It asks about a position and a payment on U's book once the admission has been matched. On the moving dates $H$ picks code 2, and on the stopped dates it picks all the 7s. This follows from the four-cycle above. No hidden selection between the two repetitions enters.

Use a fixed common blend as before. Let $h$ be its lag-one fraction and $p$ its skipped fraction. For mixtures of the ten signed preparations let $z$ be the total on Z, $m$ the combined total on R and M, $n$ the combined total on R and N, ignoring complements in each sum. By counting the dates the four observed frequencies multiplied by eight are

| Event | Count |
|---|---:|
| $b=0,H=0$ | $1+m$ |
| $b=0,H=1$ | $z+p(1-z)$ |
| $H=1$ | $3+2z+n$ |
| $c=0$ | $1+z+hm+(1-h)n$ |

This recovers $z,m,n$ even when $p=1$. Then $h=0$ and the last two rows differ by $2+z$. The four unsigned constraints, including total mass, have just the null direction $(0,1,1,-1,-1)$ in order Z,L,R,M,N. Here $m,n$ count which settings duplicate moving entries 6 and 2.

For the five positive minus negative weights the matrix of immediate mean signs is the Gram matrix of [two trines](RECIPROCITY.md). Its kernel is spanned by $(1,1,1,0,0)$ and $(1,0,0,1,1)$. The [delayed column](FIVE.md) has sum $-1/4$ on either trine. Thus the only unobserved signed direction is again $(0,1,1,-1,-1)$.

These two freedoms change **nothing even on the full dated lists** with the retained sign. At each first-cycle date L,R give opposite signs and so do M,N. In the second cycle precisely one of each pair admits the date and both admitted signs equal $c_3$. All four admit the same two stopped dates with identical signs. Hence the sum of L and R lists equals that of M and N entry by entry. This survives complementing all four. The replay checks both relations on every release.

Consequently take a classical distribution over release, date and retained sign, using the actual list frequencies. Every requested reading follows from these labels. Every equality of public mixtures is also equality of this distribution. Writing it diagonally gives an explicit positive matrix realization. It accommodates further comparisons calculated from the same labels. It supplies no coherent superposition dynamics.

**Is the extra bit necessary?** On every single release, without H the joint $(b,c)$ counts agree for Z and R if the first 7 was admitted, and for Z and N if skipped. Equal mixtures of each preparation with its complement therefore give equal reports for those two centers. In the first case the [equal-center proof](PENDING.md#a-second-test-that-survives-a-different-delayed-question) for Z,L,R gives $d_R=0$ where the measured value is $-1/16$. In the second apply the identical proof to Z,M,N using the equal Z,N centers. N has two bit-zero dates with opposite Z scores, giving $d_N=(0+2/2)/16=1/16$ in place of zero. This excludes the assumed matrix calibration on all individual releases. One extra binary answer is minimal on that domain. The special [three-setting blend](PENDING.md#when-can-two-raw-payments-restore-a-calibration) that needs no extra answer is a different experiment.

The positivity and equality tests refer to the reported lists. The law supplies payments. The choice of preparations, scoring, which labels are released and any random choice of an entry are laboratory inputs. Run `python3 -IBS parity.py` in this directory.
