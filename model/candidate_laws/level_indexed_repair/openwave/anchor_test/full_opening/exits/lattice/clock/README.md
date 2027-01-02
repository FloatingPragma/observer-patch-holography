# What observer 32 can predict with the neighbours' books

**2a · OW-03, OW-30.** On [opening 1744, setting 2](../../rhythm/README.md), one loop comparison predicts whether 32 will pay or receive at local posting $12n-30$. In **68 of the 150** archived discharges, even knowing $n$, receipt priority and *every local posting* through $12n-32$ leaves both answers possible. These 68 records form ten groups with identical information within each group. Any deterministic reader restricted to that information misses at least **30** of the 150. The collective reader gets all 150. The comparison is retrospective. The endpoint and rule were chosen after inspecting the archive.

## Two clocks on the same discharge

Use the [two oriented loops](../loops/read.py) from the earlier single-probe test. Here the payments come from the [rhythm experiment](../../rhythm/RELATIVE.md) before the final probe. A and B are grants to 34 and 37. Stations 1 and 0 each get $6n$ units, 0 on its second receipt. The stated windows include the trials with delayed A or B. We use the same late 48 postings at 32, beginning at $12(n-8)+1$ in the first archive and 241 in the $n=96$ follow-up.

* At 32 mark the first issue after a run of receipts containing a payment from 21. Repeat separately for payer 25. A double receipt can mark both clocks. Each has twelve marks in the window. Take the preceding mark too.
* At each mark include the local prefix through that issue. For every receipt include the sender's prefix through its matched issue, recursively. Match by endpoints and ordinal on that directed link. Count each included **issue** once, even if its receipt comes later. Only the recorded order and these matches enter.
* For each interval between marks, count newly included issues along each oriented loop minus those against it. Write $v_i=(x_i,y_i)$ for the two signed counts and $J_i=x_i+y_i$.

This is a comparison after sharing the books. A transfer places its issuer in the recorded past. It does not send the issuer's whole book to 32. No claim of live access follows.

## Two intervals, two forecasts

For either clock the first two interval vectors predict the next ten by $v_{i+2}=-v_i-v_{i+1}$. All 276 discharges including the controls pass. With $a=J_1,\ b=J_2$, calculate $P=a^2+b^2+(a+b)^2$ and $D=\det(v_1,v_2)$. Both are independent of which of the three phases comes first.

| Preparation | Count | $(P,D)$ on 21 | $(P,D)$ on 25 |
|---|---:|---:|---:|
| Blank | 8 | 2,−1 | 26,−2 |
| A | 26 | 2,2 | 0,0 |
| B | 26 | 8,4 | 6,2 |
| AB or BA | 54 | 6,4 | 38,12 |
| AA | 18 | 2,−1 | 6,−2 |
| BB | 6 | 42,−3 | 26,−3 |
| BB | 12 | 26,2 | 26,6 |

**On 21**, $P=2$ predicts issue byte 249 at $12n-30$. Larger values predict receipt byte 252. As a sign test ($P>2$ predicts receipt), this misses 18/42 at each neighbouring setting 1 and 3. It misses all 14 at setting 2 of opening 519. The endpoint rule is established only on the measured panel.

For example, let $n=16$ with 21 first. After A and after B all 161 local discharge entries at 32 agree. The first two interval vectors on 21 are $(-1,0),(2,-2)$ after A and $(-2,0),(4,-2)$ after B. The powers 2 and 8 predict an issue and a receipt respectively at 162. Both preparations save the same work. As a control, even the first loop alone separates these endpoint outcomes across the panel. Its power is at most 6 before issues and at least 14 before receipts. Neither the preparation label nor any earlier setup records are included in the local comparison.

**On 25**, $P=38$ gives two grants saved on the separate [13 and 16 job](../../rhythm/README.md), $(26,-2)$ gives none and all remaining entries give one. Swapping in the 21 clock misses 62/150. After A the loop contributions cancel on 25 even though both vary. They do not cancel on 21. The comparison depends on how 32 groups payments.

## Why the recurrence holds for every loop

In the [finite graph](../../rhythm/cycles.py) of setting 2, each of the seven eventual cycles has 14 service visits. This argument applies after the last grant while both supplies still sustain those cycles. There are three marks per payer per cycle. Each worker $u$ issues the same positive count $m_u$ through each of its doors per cycle.

Every station has a directed path of length at most six to 32. After seven complete cycles, every local prefix in a mark's past reaches into the repeating stretch. Follow one link per cycle towards 32, using the first cycle to secure an event at the sender. Shifting by one cycle preserves and reflects the order between events in that stretch. Each local sequence repeats and each directed issue and its receipt shift together. Thus the maximal included posting at every station shifts by one cycle as well. This holds for any starting phase.

Between a mark and the third next mark, the net signed count around any working loop is therefore $\sum_{u\to v}(m_u-m_v)=0$. This proves the recurrence, including for sums of loops. The checker also reads one repeated window per orbit in both priorities to verify the table. The archive check includes shorter stretches without assuming this sufficient warm-up.

## A periodic line and a failed positivity test

Average uniformly over the three starting phases within a trial. For $J$ and separately $J^2$ subtract the three-phase mean. Every nonconstant result has stationary, reflection-symmetric **two-point** correlations

$$C(k)/C(0)=1,\ -1/2,\ -1/2,\ 1,\ldots$$

The checker uses actual later marks through lag nine. With equal mark spacing, a positive stationary Fourier measure has $\mathbb E\cos\theta=-1/2$ and $\mathbb E\cos^2\theta=(1+C(2)/C(0))/2=1/4$. Zero variance leaves just $\pm 1/3$ turn per mark modulo aliases. The signed pair also retains orientation when $D\ne0$. Reversing its order flips $D$.

No positive Euclidean decay spectrum fits. Even the reflected matrix on dates 0 and 1 has negative second diagonal $C(2)$. More generally any nonconstant periodic scalar on this phase average returns to $C(0)$ after its period. A positive mixture of decays at strictly increasing elapsed dates can only decrease or stay fixed, even with unequal intervals or a fixed mixture of schedules. For these normalized readings the rise from $-1/2$ to $1$ costs at least $3/4$ worst absolute error. Changing the selected events or conditioning the ensemble on the lag is a different test.

This rules out that stationary decay model on these readings. The frequency is per local mark. A classical cycle produces it. Elapsed duration, propagation, a quantum field and a physical energy unit remain open.

Run `python3 -IBS read.py` here. For the preparation and cycle bounds run `read.py`, `arrival.py` and `cycles.py` in [rhythm](../../rhythm/).
