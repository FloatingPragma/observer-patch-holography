# How much flight time do the two clocks determine?

**2a and 2b.** Keep F (62737) counting receipts from 63112 and R (62742) counting receipts from F. In F periods, keep the [example clock dates](README.md) $F_k=k$ and $R_j=j+1/2$. Suppose R sends the marked reply one eighth of a period after its most recent tick. If all marked flights take the same time $D$, the exact range is

$$0<D<3/8.$$

Every interior value fits every tested book. This uses level-indexed repair v0.1. The final law remains open. The clock rates, offset, reply phase and common duration are choices of description. The bound concerns the order among the 17 enrolled histories, with no delay condition on unmarked payments.

## What the entries force

For each marked request, write $k$ for the tick on which R receives it and $j$ for R's latest tick before sending the marked answer. Use the first directed payment bearing each mark, as in the [original reader](common.py). The [bracket check](delay.py) uses the 16 nonblank marked [survey histories](survey.json.gz) through clearance and the 144 nonblank [transfer histories](transfer.json.gz) through their recorded cut. They contain 24 and 208 replies. The waits reuse launches. These are checks on the archived records.

Let $a$ be outward travel, $b$ return travel and $w$ the time from tick $j$ to the reply issue. The earlier whole ticks spent waiting are already counted in $j-k$.

| Event | Date | Local evidence |
| --- | --- | --- |
| F sends | $k+1/2-a$ | After F tick $k$ and before tick $k+1$ |
| R receives | $k+1/2$ | R tick $k$ |
| R sends | $j+1/2+w$ | After R tick $j$ and before tick $j+1$ |
| F receives | $j+1/2+w+b$ | After F tick $j$ and before tick $j+1$ |

The direct payments take positive time and records at one station are strictly ordered. Hence

$$0<a<1/2,\qquad w>0,\qquad b>0,\qquad w+b<1/2.$$

## Why the whole region works

Start with $a=b=1/4$ and $w=1/8$. The [precedence check](chronology.py) finds positive slack between pinned events on every record. Thus a strictly ordered dating exists. Within each F period the three possible interior dates for F sending, R sending and F receiving have phases $1/4,5/8,7/8$. R ticks have phase $1/2$.

Keep phases $0,1/2,1$ fixed. Map the other three phases respectively to $1/2-a,1/2+w,1/2+w+b$ and interpolate linearly between successive points. The inequalities above make this map strictly increasing. Apply it in every period to the dates of **all** events. It keeps both clocks and every ordering, including those through other stations, while giving the new delays exactly. Setting $a=b=D$ and $w=1/8$ gives the stated interval. No extrapolation to a constant delay on all ordinary payments is used.

## A comparison that would distinguish the two examples

Let F measure the elapsed interval between its own marked issue and receipt. Subtract the whole $j-k$ periods reported by R. With equal clock rates any constant relative offset cancels. The remainder is $a+b+w$. It is $3/8$ for $D=1/8$ and $5/8$ for $D=1/4$ with the stated wait. A local comparison against a half-period after those whole periods, with total error strictly below $1/8$ period, would separate the two. The comparison needs an independent fractional clock at F and the assumed wait needs calibration. The books do not supply them. Without a calibrated wait even an exact remainder leaves the split between flight and reply open.
