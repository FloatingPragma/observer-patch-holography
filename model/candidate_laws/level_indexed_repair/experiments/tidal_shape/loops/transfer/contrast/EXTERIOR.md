# Can the other readers identify a timing rule?

**2b · Level-indexed repair v0.1 · bounded Level 202 q97.** On the [fifty purchases](RETURNS.md), allow a different price for every directed contact **and** a common table that can depend on five local readings. Before looking at the returns, set aside every payment touching the six readers 33, 79, 110, 145, 186 and 215. The remaining comparisons force nearly the entire table to be a change of endpoint convention. Discard the one exceptional type wherever necessary. The other payments still force both duration ratios on all fifty purchases.

This extends the [path calibration at 110](../../../../../openRSI/switch/transit/intake/pulse/RIGIDITY.md) to contact prices and a different set of records. The test here is retrospective. Training uses the exterior books through settlement. Only the [credit forecasts](RETURNS.md) used a limit on how far into its own book 110 could read.

## What an exterior comparison determines

Take one purchase and one priority. On a retained payment from intake close $x$ at $u$ to close $y$ at $v$ allow

$$
t_y-t_x=p_{uv}+q(a,i,n,h,j)>0.
$$

Here $a,h$ are the intake widths at $x,y$. The payment is issue $i$ of the first $n$ issues in that service and receipt $j$ in the second intake. Count the issues directly from the sender's word up to the next intake or the three-issue limit, including any issues leaving the training set. Match the receipt by directed ordinal. The table $q$ is shared only within this purchase and priority. The observers need no date on a global clock.

For $Q_{ah}=q(a,1,a,h,1)$, the exterior equations force
$$
q(a,i,n,h,j)=Q_{11}+Q_{1h}-Q_{1a}
$$
apart from the possible exception $(1,3,3,1,1)$. On 31 purchases every type obeys the formula. On the other 19 this single type is free in the exterior equations. The counts agree at both priorities. To see what this means, absorb $Q_{11}$ into the directed prices and subtract $Q_{1a}$ from every date at a close of width $a$. The price now depends only on the directed contact. No interval with equal endpoint widths changes.

The [exact replay](exterior.py) builds a forest of the exterior arrows, assigning each visited close the sum of prices on a signed path. Every additional edge gives a zero difference between two paths. It eliminates the contact prices first and checks the formula for each type by integer row reduction. All types on the full comparison occur outside the six readers. The free dimension of the table is three, or four when the extra type is free. The first three freedoms are a constant and two width differences. A uniform positive price realizes a strict solution, so sufficiently small compatible changes preserve order.

## Bring back the intervals

Set aside every occurrence of the exceptional type when free. Bring back the remaining arrows, continuing to exclude 215 on the last twenty-five purchases. No equation from a different purchase enters. With $N$ the number of intakes used at 79, the reduced path equations give
$$
[21,22]_{110}=N[19,20]_{145}=N[7,8]_{186}.
$$
Each endpoint has width one. The two local continuation patterns in the [return records](RETURNS.md) determine $N$. The integer check of the ratios uses the observed grouping at 79 regardless of whether the earlier forecast was right.

## If each station can also change the handling price

Allow the separate terms $a_u(w_x)+b_v(w_y)$ of the [handling test](HANDLING.md) in addition to the contact and type table. The exterior comparison now forces
$$
q(a,i,n,h,j)=Q_{a1}+Q_{1h}-Q_{11}
$$
with the same possible exception. The five free values are a constant, two sending offsets and two receiving offsets. After dropping the free type, absorb the offsets into the station terms. The **net** handling increment at width $w$ is
$$
H_u(w)=a_u(w)+b_u(w)+Q_{w1}+Q_{1w}-2Q_{11}.
$$

With either sign allowed the ratios survive on 48 purchases. On the other two, $N=1$ and the difference between either distant interval and the one at 110 equals $H_{145}(2)=-H_{52}(2)$. The [two strict alternatives](compare.py) take the shared table to be zero, so they apply in this larger class as well. If the two net increments are nonnegative the ratios hold on all fifty. Requiring only that the separate station terms be nonnegative would leave the shared offsets unrestricted.

Run **python -IBS exterior.py** here after **python -IBS compare.py**. The first calculation checks the exterior identities and the remaining ratios. The second verifies strict dates, credits, intake patterns and counterexamples. These results concern specified additive descriptions of a payment record. They leave independent clock calibration, propagation speed, physical geometry and the final law open.
