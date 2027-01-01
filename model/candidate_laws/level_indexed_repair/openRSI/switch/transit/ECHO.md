# Can one B–W range be transferred?

**2a and 2b.** B receives from U, pays W and hears back. W receives from D, pays B and hears back. With separate measurements of local durations a pair of longer paths could determine a relative clock conversion without synchronizing origins. **The books alone do not give that conversion.** Even with comparable receipt dates, direct propagation remains confounded with local handling.

## Which paths are present?

Use the [same 48 trains](README.md) of cleared purchases. With funding at U call B the launcher and W the respondent. Interchange them when funding D. The launcher pays the respondent after hearing from the buyer. Count returns to the launcher within that grant. On the launcher's book every return takes exactly one receipt. Count what happens at the respondent in between.

| Respondent's report | Returns | Gaps between respondent's first and last receipts on this exchange |
|---|---:|---:|
| Pays straight back | 348 | 0 |
| Pays its other neighbour and hears back | 52 | 1 |
| That neighbour also visits E and hears back | 8 | 1 |

These are counts on dependent records. On direct returns the respondent issues after the receipt with no intervening receipt to date its handling. In all three cases the launcher's single tick includes both the outgoing and returning flight. A raw tick alone cannot tell which path the payment took.

**Control from door order.** The [work purchases][survey] predict eight issues by the respondent on each door if E touches the far end and nine otherwise. Its far neighbour sends three units back. For those three receptions the respondent has just paid that neighbour. The next door either pays the launcher or ends at a collector. Thus either three detours return or none do. If E is at the far end it pays back once, and the same order test at the neighbour determines whether a returning detour uses E. The [reader](read.py) checks each of the 48 predictions against the matched paths.

## What to measure on a new clock

Take U,B,W,D at 33,0,7,4. Enrol with E at 67 using U grant 11 and D grant 5 on separate copies. Test with E at 38 using U grant 28 and D grant 7. Within each opening use the two [opposite inclusions](README.md). Let $b,w$ be the elapsed readings of B and W on the U-funded detour, $b',w'$ on the D-funded one. On the first path B's interval contains W's. On the second W's contains B's. Each interval starts and ends on a receipt. The primed pair denotes the other buyer at the same placement.

Assume a fixed positive conversion $s$ from local W durations to B units, additive elapsed durations on the matched paths, and a repeatable pair of outside legs. These legs are B handling U's payment before sending to W, the B to W flight, W handling D's payment before sending to B, and the W to B flight. Both paths use the same terms in reversed pairs. Denote their sum in B units by $C$. Then
$$
 b-sw=C=sw'-b',\quad
 s=\frac{b+b'}{w+w'},\quad C=\frac{bw'-wb'}{w+w'} .
$$
Positive outside cost requires $bw'>wb'$. The two constants fitted at 67 predict both differences at 38 if handling and travel transfer together. Replacing each of the four durations by its recorded gap count of one gives zero for $C$. The records exclude that assignment. A clock resolving unequal intervals remains to be calibrated.

## What can direct replies add?

Write $F$ for the sum of the two flights. Let $x,y$ be the positive handling delays at B after U and W after D respectively, before issuing across the link. Let $z,t$ be the delays of a direct reply at W and B. Use B units throughout. If these delays repeat, the direct gaps $D_B,D_W$ at the launchers give
$$
 C=F+x+y,\qquad D_B=F+x+z,\qquad D_W=F+y+t .
$$
For these three equations alone the exact allowed interval is
$$
 0<F<\min(C,D_B,D_W,D_B+D_W-C).
$$
Indeed split $C-F$ into positive $x,y$ below $D_B-F,D_W-F$ respectively. This is possible precisely when the two upper limits are positive and their sum exceeds $C-F$. Additional readings may narrow the interval.

**Control on the complete trains.** Assign one unit to every flight and to each handling interval, with the grants kept apart. Direct gaps are four, other outer and inner gaps are eight and four or twelve and eight. Now change each B–W flight in either direction to $1+e$ and the handling immediately before every such flight to $1-e$, for $-1<e<1$. B and W receive no external grants on these trains. The sum from each incoming receipt to the next recipient is unchanged. All receipt dates on the paths remain fixed, the order of the issues is preserved and the same assignments work on both placements. This realizes the entire interval $0<F<4$ with repeatable symmetric flights. The dates in this control are supplied.

A separate measurement of $x+y$ would fix $F=C-x-y$. Measuring one direct reply's two local delays would also suffice. With the six ranges independently calibrated, the [work comparison][survey] supplies a test. On moving E from D to U the squared work distance B–W stays $79/144$. The squared parallelepiped volume of U,B,W,D stays $17/144$, while that of O,U,B,W changes by a factor $9/8$. They concern different tetrahedra. If both are proposed as proxies for the **same** reader volume at the same B–W scale, they disagree. O is an absorbing boundary and has no ranging clock.

[survey]: ../../../experiments/tidal_shape/reply_area/extension/README.md
