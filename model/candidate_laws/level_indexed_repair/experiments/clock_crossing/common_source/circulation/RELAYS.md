# Can an isolated relay keep one pace?

**Level-indexed repair v0.1 · 2a and 2b · Complete Level 0.** The final law remains open. On the [two grant orders](README.md) twelve readers have a way to test a proposed clock. If an immediate relay always takes the same time at its station, each of the twelve must distinguish the orders to reproduce the predicted interval ratios. Let the relay at 37 take longer through one door and three readers suffice.

[Plan](RELAY_PLAN.md) · [Native registrations](further.py) · [Checks](relay.py) · [Records](relay.json.xz)

## What is compared

The two single grants follow the paths in the [opening experiment](README.md). Write $s_P,s_Q,s_G,s_E$ for the first issue dates on the four paths in one order. Write $D$ for 37's issue to collection. All dates in this argument refer to a proposed common timing of the payments.

* A follows $P Q G D$ and then $E$.
* B follows $Q P D$ and then $G E$.

The twelve readers are **2, 10, 11, 12, 13, 14, 15, 19, 28, 29, 30 and 34**. At each reader take the last receipt on $G$, then the first two on $E$. Use their positions in the ordinary book, which agree across orders. Call the two successive intervals $X,Y$. Within A, $X$ contains the gap $w_A$ from $D$ to the start of $E$. That follows already from the order of the matched payments.

To compare across orders, take the times on the remaining suffix of $G$ up to arrival at 37 and the beginning of $E$ through both receipts to be repeatable. Write $d$ for the handling at 37 after $G$ toward collection in A and $e$ for its handling after $G$ toward 26 in B. Then

$$
 Y_A=Y_B>0,\qquad
 \frac{X_A}{Y_A}-\frac{X_B}{Y_B}=\frac{d+w_A-e}{Y_A}.
$$

The [planned test](RELAY_PLAN.md) assumes one positive time per directed flight and one positive handling time per station inside an isolated grant. This gives $d=e$. In fact $e\le d$ suffices for the sign. Any value except $e=d+w_A$ forces a difference. A scale and an origin chosen separately on each book preserve the ratio. If the delays and gap are fixed for every block, each reader must distinguish all $2^k$ choices through $k$ blocks. The same information can reach several readers.

For the three additional readers **4, 17 and 26**, start at their receipt on $P$ instead. Under the planned test let $q$ be the time from the first issue on $Q$ through the handling at 1 that follows it. The difference in the two first intervals is $q+w_A-w_B$, where $w_B$ runs from $D$ at 37 to the next launch at 1. This follows by adding the same $P$ and $G$ times on both arms. Setting the gaps equal forces three more differences. That equality is a controller convention.

## Two controls after the experiment

Allow handling times to depend on the outgoing door. Keep each directed flight and each such handling repeatable. For a quantity $f$ write $\Delta f=f_A-f_B$. Then

$$
 \Delta(s_E-s_P)-\Delta(s_E-s_Q)
 =(s_Q-s_P)_A+(s_P-s_Q)_B>0.
$$

The right side is one circuit including the handling before $Q$ in A and before $P$ in B. The first difference on the left is the change in the interval from the receipt on $P$ to the first on $E$ at each of 4, 17 and 26. The second is the corresponding change from $Q$ to $E$ at each of 30, 19 and 10. Offsets within each path cancel. Each reader can divide by its own unchanged interval between the two receipts on $E$. Either the first trio must see an increase or the second trio a decrease, possibly both. This sign test needs no conversion between the readers' units. Subtracting the two numerical changes would require one.

The dates below attain both choices. Use one unit for each flight and each immediate handling except as shown. A long handling on an outgoing door applies whenever that door is used to forward within either single grant. A fresh launch has no preceding handling charge. The fill has a common later schedule, as in [the date calculation](common_dates.py).

| Handling exceptions | A launch dates | B launch dates | Other readers with different dates |
|---|---|---|---|
| None | 8, 80 | 0, 32 | Twelve |
| None | 0, 72 | 0, 24 | Fifteen |
| 37 toward 26 takes 9 | 8, 80 | 0, 24 | 10, 19, 30 |
| Also 1 toward 2 takes 17 | 0, 88 | 8, 32 | 4, 17, 26 |

In the last two rows $w_A=w_B=8$ and $e=d+8$. In the last row the first passage through 1 on $G$ adds sixteen to A before $G$ starts, whereas B starts $G$ on a new grant. Both rows keep every contact duration positive. At 19 the first row gives $(X,Y)=(120,4)$ versus $(112,4)$. Those numbers are assigned. The native records give the order and the reports.

## What the readers received

For seed 63452 the code AAABABBB ran at both priorities and in both work orders. The thirteen separate pairs in [the replay](further.py) reproduced every ordinary word. Among the twelve readers the first receipt carried a fresh mark of 17 for even stations or 4 for odd stations exactly on A. The three on $P$ used 19 or 10 and saw a fresh mark exactly on B. All **37,872** reports after the opening agreed with the independent ticket calculation. In each row of the table the indicated readers could choose the dates using those marks. Both donors use their own first entry. The check covers every issue and receipt. There is no simultaneous thirteen-pair detector in this test.

[The earlier-exchange test](ANCHORS.md) drops steady travel during the grants. Neither comparison supplies a physical duration. The [bounded Level 202 experiment](../../../source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/race/TURNS.md) uses other openings and other readers. Its registrations are separate evidence.
