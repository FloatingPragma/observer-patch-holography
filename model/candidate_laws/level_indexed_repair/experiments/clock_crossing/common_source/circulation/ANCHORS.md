# Can the earlier exchanges calibrate the later comparison?

**Level-indexed repair v0.1 · 2b · Complete Level 0.** The final law remains open. On the [two grant orders](README.md) an unchanged shape of three earlier exchange times on each of sixteen links forces at least three readers to change their relative timing later. No constancy of travel or handling is needed during the grants. Any positive relative allowance in this calibration permits a different answer on a single block.

[Opening and grants](opposed.json.xz) · [Path check and competing dates](anchors.py) · [Steady relay test](RELAYS.md)

## A test before the two grants

Take the ordinary opening, seed 63452, under each priority separately. The following three paths avoid 1 and 37 and have no common station.

* 17, 18, 11, 14, 29, 30
* 26, 25, 8, 5, 16, 19
* 4, 9, 6, 3, 12, 15, 10

For each adjacent pair find three payments alternating in direction and ordered the same way at both ends. The [check](anchors.py) finds all 48 on each opening by matching the directed tickets in the two books. Each path starts on $P$ and ends on $Q$. Later, in A, the first receipt on $P$ precedes the first on $Q$. In B the reverse holds. No service timestamps enter either comparison.

Give each event a proposed date increasing along its book, with each receipt strictly after the corresponding issue. Consider a reader using only the ordinary local book to choose dates, up to its own scale and origin on each run. Such a reader's dates in B are a positive affine function of its dates in A throughout the opening and one block. It can use the entire book, even the entries after the event.

**Calibration hypothesis.** For the three payments on each link, the ratios of the three flight durations are the same in A and B. Allow a different positive multiplier $\lambda$ on every link. Within one run each flight may take a different time. The ordinary books give the endpoints and directions. They do not measure those three durations.

## Why this fixes the conversions

At adjacent readers $u,v$ let $x_i,y_i$ be the two endpoint dates in A in increasing order for $i=1,2,3$. Thus $y_i-x_i$ has alternating signs. Write $F_u,F_v$ for the two affine changes. The calibration gives

$$
 F_v(y_i)-\lambda y_i= F_u(x_i)-\lambda x_i.
$$

If either side is constant, both are the same constant. Otherwise $y$ is affine in $x$ on the three pairs, so $y-x$ cannot alternate signs twice. Thus both changes have slope $\lambda$ and the same intercept. This propagates over a path of such readers, preserving the order of its endpoints. At least one reader on each path must depart from an affine change. The three paths are disjoint.

The bound is attained. Prefix the [three-reader construction](common_dates.py) (last row of the [relay table](RELAYS.md)) by a common dating of the opening with unit flight times. Its two tables then differ at just 4, 17 and 26 among the 36 ordinary readers. Hence the lower bound is three even with separate scales and origins and arbitrary handling during the test.

## Errors on an actual clock

Let the ratios of B to A flight durations on a link be $\lambda_i$. The two slopes lie between the smallest and largest $\lambda_i$. To see this, choose positive weights on $x_1,x_3$ summing to one with mean $x_2$. Subtract the middle equation from this weighted mean in $F_v(y_i)-F_u(x_i)=\lambda_i(y_i-x_i)$. The $F_u$ term cancels, leaving the slope of $F_v$ as an average of the $\lambda_i$ with weights proportional to the absolute flight times times the interpolation coefficients (one for the middle term). All weights have the same sign before normalization. Interchanging $x$ and $y$ gives the other slope.

For example, if all ratios are within $\epsilon$ of one on a common scale, at any later A date $T$ each edge gives

$$
 |F_v(T)-F_u(T)|\le 2\epsilon(T-t)
$$

where $t$ is the issue date of any of its three payments. Subtract the change on the flight and bound the two slope errors from the endpoints to $T$. The three terms have lengths equal to the flight duration and the two remaining times. Their sum is $2(T-t)$. On a path use the sum of the edge bounds. For endpoints $a,b$ with first dates $T<T'$ in A, reversing them in B requires that sum at $T$ to exceed $(1-\epsilon)(T'-T)$. This test needs a measured separation and a calibration bound.

## How small a change can escape?

For any integer $K>16$, start with the unit-flight dates above. Put the opening before zero and multiply its dates by $K$. Within the block keep dates through 24 and stretch later spacings by $K$. In B shift the opening and every entry after the first two in the block at 4, 17 and 26 forward by 16. Their first two dates in B were already 16 later. Those three complete books now differ by just an origin. All 33 remaining ordinary books keep their exact dates.

The [ticket check](anchors.py) verifies the two orders and both priorities at $K=17$ and $10^9$. For all $K$ the following argument applies. The two tables start with unit flights and respect the hidden order of admissions. The first two entries at each of the three shifted readers are at most 22. The third comes after 88. The gap after the second stays positive. All flights touching the shifted tail start after 24 and have length $K$ before the shift. All earlier flights touching the unshifted first two entries have length one. The common opening ends at or before $-K$ before the shift. Thus every changed flight has length $K\pm16$ instead of $K$. This comparison includes the opening. The tickets on either side of the change of slope at 24 have equal original dates across orders except for the first circuit and the donor issues. The first circuit finishes by 23 in either order. Both orders start $G$ at 32 and $E$ at 88, with the fill after 256. The donor issues to collection have no receiving worker. Even the controller's separation of the two singles and the fill survives the change.

Consequently even a relative change of at most $16/K$ can allow all 36 readers to keep their local intervals on one block. The example uses an arbitrarily large separation of scales. It does not evade the [alternating three-block test](README.md) with one conversion for a whole run. No physical unit or calibration precision is claimed.
