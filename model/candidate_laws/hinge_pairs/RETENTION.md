# Can neighbours recover the balance after one home loses its reports?

[Plan](RETENTION_PLAN.md) · [Reader](retention.py) · [Independent account](retention_trial.py) · [Tests](test_retention.py) · [Pairs](retention.json) · [Corners](../hinge_corners/retention.json)

**Yes, including the part retained between deliveries.** After calibration an erased home's neighbours recover 26,460 missing words on three openings and 2,100 local balances. Hinge Pairs and Hinge Corners each give these totals. The reading is squared packet strength in normalized units. A physical energy scale, the entropy comparison and the source of gravity remain open. The final law remains open.

## 2a · Erase after calibration

Run each [registered preparation](RETENTION_PLAN.md) for 40 deliveries, with an independent array replay. Name homes by their row after the [scramble](turn_trial.py). The seed fixes that address book. Calibrate contacts, slot matching and local order from the [two corner differences](TURN.md) by group 32. The first signs fix orientations and two first groups give the [gain](LINK.md) $g$. Keep just this correspondence, orientation and gain. Discard the response estimates and every earlier amplitude. On groups 33 through 40 withhold each home in turn. The test removes the reports after delivery. The law continues to deliver all replies.

Suppose $i$ has lost a reading sent by $j$. Follow one of its three slots. Another neighbour $k$ of $j$ received a reply to the corresponding slot. Undo the sign heard there to get $y_{jk}(t)$. If $x_{jk}$ denotes the input to $j$ from $k$, reflection gives the missing aligned reply

$$
y_{ji}(t)=y_{jk}(t)+g(x_{jk}(t-1)-x_{ji}(t-1)).
$$

Restore the sign for the lane into $i$. Either choice of $k$ works. Each row of the reader accesses only the other homes within two contacts. Both recoveries agree with every held word at groups 34 through 40. Copying the other reply without the difference misses every word on these runs. This is classical error correction for a known erasure.

## 1 and 2a · What remains at that home?

Use raw integer units until the last step. The three slots give a vector at each lane. Let $U_t$ be their sum over incoming lanes at $i$. A neighbour's aligned return at $t+1$ plus $g$ times the recovered input at $t$, divided by $2g$, gives the mean vector $m_t$. Check all three copies. Write $K$ for previous minus next slot in the recovered cyclic order. The [local recurrence](TURN.md) fixes the divisor $d$ from groups 34 through 39 whenever some coefficient on the left is nonzero.

$$
d(m_{t+2}-g^2m_t)=U_{t+2}+g^2(U_t-6m_t)+2gK m_{t+1}.
$$

There are no ties here. The test retains a tie for a silent sequence. On Pairs the counts of homes at divisors 5, 7 and 9 are 209, 200 and 11. All 420 have divisor 5 on Corners.

### Six numbers suffice

Let $r=d-3$ be the number of internal lanes per slot. Write $R$ for copying a slot into these lanes and $T$ for their signed turn. Directly from the [Pairs](kernel.py) and [Corners](../hinge_corners/kernel.py) rules, $T^2=-I$, $T^T=-T$, $R^TR=rI$ and $R^TTR=K$. Internal input $z_t$ evolves by $z_{t+1}=gT(2Rm_t-z_t)$. From the constant copies at launch, every $z_t$ lies in the column space of $V=[R,TR]$. Two successive comparisons yield

$$
b_t=d m_t-U_t=R^Tz_t,\qquad
V^Tz_t=\binom{b_t}{b_{t+1}/g-2K m_t},\qquad
V^TV=\begin{pmatrix}rI&K\\-K&rI\end{pmatrix}.
$$

The Gram matrix is positive definite since the largest singular value of $K$ is $\sqrt3<r$. Thus for $a=V^Tz_t$ the retained square is $a^T(V^TV)^{-1}a$. Add the nine incoming squares and divide by $g^{2t}$ to obtain the local amount $E_i(t)$ in launch units. Using external words alone misses all 2,100 balances on each law. Adding only the lower bound $b_t^Tb_t/r$ misses all of them too.

**Boundary of the result.** A single sum loses three directions even in this six-dimensional space. With arbitrary initialization its orthogonal complement would have dimension $3r-6$. The complement is invariant under the turn. Such a component adds nothing to any mean and rotates without changing any future message. The tests construct its projector independently for both orders and each divisor. The specified launches exclude it. The inversion gives the minimum compatible square if one allows that larger space.

## 2b · Independent transfer account

Use the original receipts including the missing home. Start with the launch vector read at its neighbours. Multiply its squared norm by the divisor, independently checked against the first two deliveries. For each subsequent group let $F_{ij}$ be the three squared words received by $j$ from $i$, summed and divided by $g^{2t}$. The normalized reflection preserves the squared norm. Internal turns retain their share in the same home. Hence

$$
E_i(t)-E_i(t-1)=\sum_j(F_{ji}(t)-F_{ij}(t)).
$$

Integrate from launch and compare at groups 34 through 38. All local equalities hold exactly, so the net change in any region equals its boundary transfers by cancellation. This extends the [Hinge balance](../hinge/BALANCE.md) to retained comparisons. Both accounts use shared calibration and reports. The first reconstruction can discard the earlier transfers. The second uses no inversion of the retained comparisons. No comparison here identifies physical work or a particle mass.

```sh
python -B -m model.candidate_laws.hinge_pairs.retention_trial
python -B -m model.candidate_laws.hinge_pairs.retention_trial --control
```
