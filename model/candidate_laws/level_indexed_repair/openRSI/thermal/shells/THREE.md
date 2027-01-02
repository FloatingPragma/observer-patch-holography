# Three replies distinguish two timing predictions

**2b · OW-27 · bounded Level 202 opening 1486.** Observer 23 can tell which of two intervals takes a larger fraction of a run **without knowing the duration of a single tick**. If transmission preserves those fractions, observers 40 and 10 must see the same ordering. The new trials pass the predicted direction on entry counts but fail exact transfer on those clocks.

[Forecast](THREE_PLAN.md) · [Registration commit](https://github.com/FloatingPragma/observer-patch-holography/commit/96a3ba915dc17188ef23a4e4f49f1535b184a640) · [Native records](three.json.gz) · [Replay](three.py)

## What to compare

Use command 1 after clearance. Give x to 3 in A or 21 in B, with y at 10. Compare (120,360), (120,240) and (80,160) at both intake priorities. Both worker traversals agree. Follow four lists of three local readings each.

| Symbol | Observer | Events |
|---|---|---|
| X | 40 | Second, fifth and sixth issue to 23, immediately after receipt 4, 13 and 16 |
| P | 23 | Matched arrivals from 40 |
| S | 23 | Fourth, thirteenth and sixteenth issue to 10 |
| Y | 10 | Matched arrivals from 23 |

Match by directed ordinal. The two streams meet in 23's notebook. Some S entries precede the corresponding P, so these pairs cannot all represent forwarding the same signal.

For three increasing dates $z_1,z_2,z_3$ on one observer's clock put $r(z)=(z_2-z_1)/(z_3-z_1)$. This fraction increases with the middle date and decreases with either endpoint. It is unchanged by clock origin or choice of unit.

* A records P before S, then after, then before. Thus $r(P)>r(S)$ for **every** strictly increasing clock at 23.
* B records after, before, after. Hence $r(P)<r(S)$.

If each direction separately preserves intervals up to a constant gain, then $r(X)=r(P)$ and $r(Y)=r(S)$. In particular $r(Y)<r(X)$ in A and $r(Y)>r(X)$ in B. This is a test of timing under stationary transmission. The same two endpoint fractions cannot transfer unchanged across placements on that hypothesis.

## A direct check with signed entry counts

| Placement | r(X) | r(P) | r(S) | r(Y) |
|---|---:|---:|---:|---:|
| A, either priority | 3/4 | 7/9 | 53/72 | 85/116 |
| B, ordinary | 3/4 | 13/18 | 55/72 | 33/43 |
| B, reversed | 3/4 | 13/18 | 55/72 | 65/86 |

All twelve cases reproduce the forecast at 23 and the sign at 10. The six timing comparisons per placement repeat a common pattern. They are deterministic checks, with no estimate of independent statistical significance. **Neither equality holds.** For instance, write $P_i=aX_i+d_i$ for any positive a. The middle delay minus the interpolation of the other two at fraction $r(X)$ equals $(P_3-P_1)(r(P)-r(X))$. Thus the spread of the delays must be at least $72/36=2$ entries at 23. This allows handling or a poor choice of clock.

**Resolution.** Keep X's counted fraction exact. The middle arrival at 10 differs from the three-quarter interpolation of its neighbours by −2 entries in A, +1.5 in ordinary B and +0.5 in reversed B. If each of the three dates at 10 can move by at most $u$ entries, this residual can change by $2u$. All signs survive $u<1/4$. At a quarter, moving both endpoints later and the middle earlier gives equality in reversed B. Exact entry numbers carry no independent guarantee of this time resolution.

The short control (40,240) gives after, after, before in B as predicted, under both priorities. There was no sign forecast for the short runs. Their counted $r(Y)$ actually lies above 3/4 in A and below it in B. Even A's alternating order at 23 did not suffice to force a sign at 10 on these clocks.

## A second test using only common pulses at the ends

Suppose both ends instead give their three dates fraction 3/4 as in the [pulse comparison](PULSES.md) with a repeatable offset to the next issue at 40. Express X and Y in 23's units with separate positive affine conversions. Define $H_i=(P_i-X_i)+(Y_i-S_i)$ and $g_i=S_i-P_i$. The triplet $Y-X$ is affine in pulse index. Thus

$$
H_2-\tfrac14 H_1-\tfrac34 H_3
=\tfrac14 g_1+\tfrac34 g_3-g_2.
$$

This is positive in A and negative in B for any increasing clock at 23. With signed entries at 23 it is exactly +3 or −3. H sums two directional lags on two streams. It is not a flight time along one ray.

A physical clock or propagation law must still be established independently. Even exact transfer cannot distinguish constant handling from travel. For a time delay or a bent bearing one needs an identified signal on a calibrated route and a comparison with the same source. Run `python3 -IBS three.py` here or `python3 -B acquire_fronts.py --three` in the project environment to repeat the acquisition.
