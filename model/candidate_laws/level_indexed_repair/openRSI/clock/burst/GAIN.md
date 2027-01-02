# Can 40 or 19 compensate from the records already received?

**2a and 2b · Level-indexed repair v0.1, bounded Level 202, seed 1486.** Use the [same comparisons and notation](README.md). Allow a local device to recall its full signed book, grants, reports and the proper dates of all its entries. It has no external phase signal, field sensor or advance copy of the choice at 23. Its initial configuration is the same on matched settings.

## At 40 no new report is available

In the [reader](read.py) flip just the first purchase bit at fixed priority, opening, command, spacing, later choices and shift. At 40 both the signed book and the reported counts agree. There are no local grants. The last receipt before the two triples is at $C-8+f$. The first triple is at $C-6$. Both are before the plane arrives there, since

$$
C-8+2f < C-4,\qquad C-6+f<C-4\le U-a .
$$

Keep the calibration through the first triple. All earlier local dates are the same proper dates in both runs. The second triple precedes the next receipt in the book.

In the blank the second triple is due four proper units later. Any deterministic controller fed just these records and proper time must make the **same wait** on the bright case. Until payment it can receive no new information without changing the book. This includes internal memory evolving continuously in proper time under a fixed autonomous rule. With a plane across the laboratory and the handling options in [the second test](README.md), that wait makes 40 lose to 38 on both priorities. The reversed order at 23 excludes the whole class under these assumptions.

## At 19 there is a report, but how fast must the clock run?

Keep the other devices on the pilot. The signed books and reports at 19 agree through receipt $K-1$. At K the bright count is one higher. Give 19 the correct tag on that receipt. Suppose its phase advances at one unit per proper unit from the previous triple until the tag, then at any rate between zero and $\eta$ per proper unit. Each four units of phase pay one triple. Grant the controller the pulse profile and flight split for the calculation after K.

Write $x=2-f$ and measure chart time y from receipt K. Put

$$
g(y)=1/F(U+y),\qquad I(y)=\int_0^y g(v)\,dv,\qquad
D=\int_{-a}^0(1-g(v))\,dv>0 .
$$

Here a is the half-width in **chart units**, $0<a\le2$. At K the counter has advanced $4-x-D$. The [two order comparisons][two] allow the next triple at any $y\in[0,x]$ and require the following one exactly at $x+4$. They apply when those two dates alone are free. Thus the sharp rate cap needed through these payments is

$$
\eta_{\min}(x)=\max\{H(x),H(x+4)\},\qquad H(y)=\frac{y+D}{I(y)} .
$$

The deadlines require progress $x+D$ and $x+4+D$ after the report. Conversely run at the displayed cap to the first payment, reached no later than x. Run at a constant rate to spend the remaining four units by the second deadline exactly. The second inequality ensures this rate is available. Resume pilot timing afterwards. This is a construction on the two freed dates. The law has supplied no such control.

## Even an unknown split gives a strict lower bound

For every $0<x<2$ the first deadline alone requires
$H(x)>F(U)(1+D/2)>1$. No fixed finite rate suffices for all splits, since $H(x)$ diverges as x tends to zero. The best split for these two deadlines can also be located without a search over calibrations.

The sign of the derivative of H is the sign of

$$
J(y)=I(y) F(U+y)-y-D .
$$

This function starts at $-D$ and increases strictly, with derivative $I(y)F'(U+y)$. Already $J(a)>0$. To see this, put $c(v)=\cosh(\alpha v)$, where the rising part of F starts at $U-a$. For $0<v\le a$,

$$
\frac{c(2a)}{c(2a-v)}\ge c(v)>2-\frac1{c(v)} .
$$

Integrate from zero to a. The left side gives $I(a)F(U+a)$ and the right side gives $a+D$. Hence H has a unique minimum at $0<y_0<a$. The later requirement $H(x+4)$ increases throughout. It overtakes the first exactly once before $y_0$, where the two are equal. This crossing gives the **minimum possible cap over all splits**. On a blank $D=0$, $I(y)=y$, and unit rate works.

An independent measurement of clock rate or of an earlier warning signal could distinguish the remaining accounts. Phase control and a flat traffic explanation both still fit.

[two]: ../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/pulse_clock/README.md
