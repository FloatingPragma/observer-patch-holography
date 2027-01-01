# Can two receivers bound the gap between successive issues at 12?

**2a and 2b · Level 202, q97, seed 1477, preparation B.** After receipt 184 observer 12 pays 5, then 25, then 27. Call the duration between the last two issues $L$. It is the missing issue interval in the [loop measurement](BYPASS.md). **The receiving clocks at 25 and 27 can bracket $L$** if they have comparable units and travel time repeats on each of these two directed links. Even without reading any dates at 12, the books rule out a fixed time price per issue and another per receipt at each receiver under that travel assumption.

## Which records are compared?

Use the [twelve-buyer continuation](GAPS.md#the-record) from 18's receipt 57, with the original grants $(4,1,1,0,0)$ at 5, 12, 25, 35 and 27. The [replay](issues.py) checks the [original archive](../../experiments/tidal_shape/loops/source.json.gz) through the [six-book reader](bypass.py). There are no new grants, holds or registrations.

Write $Y=12$, $Z=25$, $X=27$. Keep Y's issues to Z and X in order. They alternate exactly 37 times, Z first. The two issues of interest are number 11 on each directed contact. Both carry the same local receipt count 184. The [receipt dial](../../SPEC.md) has no step between them. Y records their order and the turn of its paying hand. Interpreting that turn as a duration needs an independent calibration.

Let $z_i,x_i$ be Y's respective issue dates to Z and X, and $Z_i,X_i$ the dates of those payments' arrivals on the receiving books. Indices here are **directed payment ordinals since the cut**. For example $Z_{11}$ is the date of receipt 126 at 25. Assume strictly increasing local dates. On each directed link let a difference of arrival dates equal the corresponding difference of issue dates in comparable units. This allows different positive travel times to the two receivers and independent clock origins. Every comparison below uses differences within a single book.

## Six sends bound the gap

The selected issues, the arrivals they identify and the recorded order at Y are

| Issue at Y in order | Receiver | Receipt count there |
|---|---|---|
| $z_{11}$ | Z | 126 |
| $x_{11}$ | X | 134 |
| $x_{25}$ | X | 172 |
| $z_{26}$ | Z | 156 |
| $z_{37}$ | Z | 185 |
| $x_{37}$ | X | 207 |

Take the difference of the longer and shorter spans in each of the two enclosures. With $L=x_{11}-z_{11}$,
$$
\begin{aligned}
 U&=(Z_{26}-Z_{11})-(X_{25}-X_{11})
    =L+(z_{26}-x_{25}),\\
 V&=(X_{37}-X_{25})-(Z_{37}-Z_{26})
    =(z_{26}-x_{25})+(x_{37}-z_{37}).
\end{aligned}
$$
Both extra gaps are strictly positive. Thus
$$
 \boxed{\max(0,U-V)<L<U.}
$$

An observer can first test the prerequisite $U,V>0$ without knowing the relative clock unit. A necessary condition is
$$
 \frac{Z_{26}-Z_{11}}{Z_{37}-Z_{26}}
 >
 \frac{X_{25}-X_{11}}{X_{37}-X_{25}} .
$$
Uniform receipt ticks give $30/29$ on the left and $38/35$ on the right, in the wrong order. This comparison of ratios cancels one unknown constant rate per receiver. The numerical interval for $L$ itself requires a relative unit.

## Paying for issues as well

Allow each receiver to charge a nonnegative duration for each issue and a separate one for each receipt. Take prices $p,q$ at X and $r,s$ at Z, with the unit conversions absorbed. All prices are fixed within their respective classes. Count entries after the first endpoint through the second.

| Dates | Local receipt counts | Issues | Receipts |
|---|---|---:|---:|
| $X_{11}$ to $X_{21}$ | 134 to 161 | 30 | 27 |
| $Z_{11}$ to $Z_{22}$ | 126 to 148 | 22 | 22 |
| $X_{28}$ to $X_{37}$ | 180 to 207 | 27 | 27 |
| $Z_{29}$ to $Z_{37}$ | 163 to 185 | 22 | 22 |

The first Z span encloses the first X span in the issue order at Y. The second X span encloses the second Z span. Consequently
$$
 30p+27q < 22r+22s < 27p+27q .
$$
This would require $3p<0$. The contradiction already follows from these two enclosures. No restriction on the shape of Y's clock was used beyond order.

## A control with one extra price

Assign one unit per issue at either receiver. At X assign two per receipt. At Z assign five per receipt from Y and one per receipt from anyone else. These retrospective prices are supplied. They give $U=4$ and $V=3$, hence **$1<L<4$** in these artificial units. Every value in the open interval works for all 74 matched launches on this projection.

To check this, choose the issue to Z at ordinal 11 as the origin at Y. Set
$$
 z_i=Z_i-Z_{11},\qquad x_i=X_i-X_{11}+L.
$$
For each receiver the constant origin can accommodate any fixed positive delay. At both endpoints 1 and 4 the replay checks all adjacent inequalities in weak form. At 1 the last two issues tie. At 4 the issue to X at ordinal 25 ties the issue to Z at 26. Every adjacent difference is affine in $L$ and all are positive at 2, so every interior value preserves strict order. The two enclosures exclude the endpoints and everything beyond them.

The projection retains the receivers' local entries for pricing, Y's order of issues to those receivers and their directed matches. Other local entries at Y may be inserted in order. The fit imposes no delay or matching constraints on reverse payments or on other links. Extending it to a full physical calibration is open.

## What to measure next

Compare the two ratios first using independently dated intervals at X and Z. If the test passes, convert their units and use the bound on $L$ in the [loop formula](BYPASS.md#the-loop-formula). Each bound on $L$ gives the corresponding bound on each of the six inferred intervals, with the same additional uncertainty from net travel asymmetry. Include any measurement and unit errors before testing the inequalities. Changes in travel time on either of the two outgoing links can also change the ratios. The archive alone establishes the order and event matches.

Run **python3 -IBS issues.py** in this directory to check the two enclosures, prices and control.
