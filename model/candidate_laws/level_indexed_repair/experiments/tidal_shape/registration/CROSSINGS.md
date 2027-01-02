# Two receipt clocks change their order twenty times

**2a and 2b · Bounded Level 202 opening 1486 · OW-27.** A payment from 21 to 38 can leave after receipt **one** at 21 and become receipt **one** at 38. They switch roles at receipt **two** and switch back at **four**. These three payments already exclude assigning one constant duration per receipt to each observer in a common strictly causal comparison, even with different units, origins and arbitrary variable handling and registration. This is a restriction on a clock reading. It does not establish a gravitational rate change.

## The measured ordering

[On all 496 pairs of priorities](../../../openRSI/clock/returns/UNEQUAL.md), match each directed payment by occurrence. For each send count all positive receipts already on the sender's book. Compare the ordinal of that receipt on the recipient's book, counting all payers. The two numbers agree on 41 directed comparisons common to the 992 histories. In particular,

| Same local receipt number $k$ | Sender | Receiver |
|---|---:|---:|
| $1,4,7,\ldots,28$ | 21 | 38 |
| $2,5,8,\ldots,29$ | 38 | 21 |
| $84$ | 21 | 38 |

In any proposed common dating let $t_i(k)$ be the date assigned to observer $i$'s receipt $k$ and write $\Delta(k)=t_{38}(k)-t_{21}(k)$. Assume the recipient's registered payment is strictly later than the sender's enabling receipt. Each listed comparison forces $\Delta(k)>0$ when 21 sends and $\Delta(k)<0$ when 38 sends. The signs alternate twenty times. A monotone drift cannot do this. Even a polynomial difference in receipt index would need degree at least twenty. Equal counts here are separate local events. No identification of the two observers' clocks is assumed.

In a pre-pulse account with reciprocal flight length $q>0$ in common time units, $\Delta(1),\Delta(4)\ge q$ and $\Delta(2)\le-q$. Thus

$$
[t_{38}(4)-3t_{38}(2)+2t_{38}(1)]-
[t_{21}(4)-3t_{21}(2)+2t_{21}(1)]\ge6q.
$$

For example the date triples $(0,4,6)$ and $(1,3,7)$ at 21 and 38 attain equality locally for unit flight and immediate relaunch. This test requires some variation in the intervals represented by the recorded credits. Irregular sampling of an ordinary clock suffices. It also applies to affine readings of $S$ in the proposed supported laboratory whenever handling is strictly positive and the phase increments are nonnegative.

## Why a small absolute bound on varying waits still leaves the range free

[The variable delay construction](../../../openRSI/clock/returns/ECHO.md) preserves the registered books for a supplied fixed flight length. [The two-return bound](README.md) requires nonzero wait variation at a fixed calibration. Now allow the nominal flight and detector split to vary. The following family fits under *any positive absolute cap* on departure from its own nominal registration delays.

Scale the published laboratory uniformly by $0<q<1$. Keep handling 1, recovery and sponsor period 4 and registered send-to-receipt interval 1 in the nominal comparison, so each flat flight takes $q$ and its subsequent registration wait takes $1-q$. All nominal dates of existing registered events and triggers are unchanged. On the supported plane use $u=t-Z_i$, with $Z_i$ the scaled projection of each site, $S'=1/F$ and $0<S'\le1$. Retain the local proper date $S(\hat u)=t-Z_i$ for every nominal event dated $t$ at $i$. A flight from actual phase $\hat u$ has increment $\delta=q+Z_i-Z_j\in[0,2q]$. Give the receiver the proper wait

$$
 \rho=1-q+\delta-\big[S(\hat u+\delta)-S(\hat u)\big].
$$

First arrival plus this wait reaches the prescribed receipt, since $\delta+1-q=1+Z_i-Z_j$. The proper intervals between any two registered events at one laboratory thus agree exactly with the nominal intervals. The same calibrated function of first arrival phase and link works on every journey of that preparation. For nondecreasing $F$ the correction is nondecreasing per directed link and lies in $[0,2q]$. For an absolute tolerance $\epsilon>0$ choose $q<\epsilon/2$. Even a cap on the sum across a fixed finite number of flights can be met by scaling further. This uses a supplied profile-dependent detector response. It varies the calibrated split, keeping the effective half-period fixed. A bound on the **whole** registration delay, an independent length, or a measured first arrival would constrain that freedom. The family does not keep the orientations inferred by assuming constant waits at earlier ties.

## A comparison independent of units, offsets and turnaround

The late comparisons at 23 select **payments 50 and 51 in each direction** on the 21–38 link in every setting. For those two trips let $A_i$ be the actual issue at 21, $B_i$ the first physical arrival at 38, $C_i$ the issue back at 38, and $D_i$ the first physical arrival at 21. Use each observer's own stable proper clock. The comparison

$$
 R=\frac{(B_2-B_1)(D_2-D_1)}{(A_2-A_1)(C_2-C_1)}
$$

cancels two independent positive unit factors and both clock origins. Fixed direct flight times in the static flat account give $R=1$. On the increasing linear tail with $F'=b>0$, the map from sending to first arrival in proper units is $S(u)\mapsto S(u+\delta)$ with derivative $F(u)/(F(u)+b\delta)$. If $F_{\max}$ bounds $F$ on the two emission intervals, the mean value theorem and the two increments summing to $2q$ give

$$
 R\le \frac{1}{1+2bq/F_{\max}}<1.
$$

Either transit can be along a wavefront. The test needs no common unit, known $q$, fixed turnaround or bound on subsequent registration waits. Its resolution still depends on $q$ and the profile. **The four raw credit differences are all 3** using registered receipts and ending the issue count after the latest receipt. Their product gives one, but these are neither verified first arrivals nor calibrated proper intervals. A separate timestamp for the first arrival is needed. Motion, clock drift and changes of optical path would require controls of their own.

**An independent calibration of the length.** Apply the same four event definitions to the first two trips before onset. For stable clocks and static reciprocal flights, $\lambda=(A_2-A_1)/(B_2-B_1)$ converts intervals at 38 to 21's unit. Consequently $2q=(D_1-A_1)-\lambda(C_1-B_1)$ in that unit. Dividing by $A_2-A_1$ removes the remaining scale. With uncertain intervals use the lower bound on the first difference and the upper bound on the product. A positive remainder would bound the distance from below and complement the [upper bound from the two registrations](../../../openRSI/clock/returns/FLIGHT.md). Substituting the recorded credit numbers gives zero for the remainder, consistent with the failure of constant receipt intervals above. The positive first-catch comparison is still to be made.

Run `python3 -IBS crossings.py` for the signed comparisons and exact controls. The controls use the tail's exponential coordinate and, separately, constant rates to check the variable delay bounds.
