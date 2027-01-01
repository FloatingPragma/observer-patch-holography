# Four returns and a local clock test

**2a and 2b · [Apparatus and replay](README.md).** The measured signs come from the sequence of payments itself. The grant split sets the relative timing. Both features are necessary for the observed counts.

## Eight exchanges

Number the near station's door towards its buyer zero. On its next two doors one pays the outer station and the other pays a collector. Number the outer station's door towards the near station zero as well. Either station can read which of these doors it paid.

With no initial surplus in a branch, let $x,y$ be the two next doors and $b$ the extra credit returning from the outer station. Start at $(0,0,0)$. At each purchase the near station pays $1+b$ consecutive doors beginning at $x$. Score one reply if these include zero. Advance $x$ by $1+b$ modulo three. If the outer door was used, $b$ for the next purchase is one exactly when $y=0$, and $y$ advances one place. Otherwise set $b$ to zero and leave $y$ alone. This follows because the outer station can pay back between two successive issues at the near station.

Both orientations return to $(0,0,0)$ after eight purchases. The respective reply words are **10100100** and **10010100**. They have least period eight since there are three ones. In every cyclic window of four entries there are one or two replies. In the complementary four entries there are two or one. Thus the bit $b_j$ obtained by subtracting one from the count satisfies $b_{j+4}=1-b_j$. The pair $(b_j,b_{j+2})$ runs through all four binary pairs once at even origins and once at odd origins. This proves the fair marginals and frequencies at the stated sampling times. No independence assumption enters.

## What a pulse can change

Use the [branch balance](../../../../../COUNTS.md). One surplus unit near has weight 1 and one outside has weight 3, modulo eight. Add the cumulative contributions of the doors already paid. On each issue add the weight at the sender minus the weight at the recipient, counting an exit as zero recipient weight. Full turns add zero modulo eight. A normal purchase increases the sum by one and other branch transfers conserve it. A grant of $m$ near and $n$ outside therefore advances the residue by $m+3n$. When $m+n=4$ the four splits with $0\le n<4$ give all four even advances.

Balance alone cannot ensure that a detector has returned to its repeating regime. [The replay](check.py) checks the individual receipts after the transient against the predicted rotations of the two words, including the unmodified comparison and both receiving priorities. In each 64-exchange block it checks groups 16–62. At 32 spacing it checks 16–30.

Use arm order A,C,B,D for a reading. For X+ start each buyer with the surplus described in the [setup](README.md). Place two extra units near on B and two outside on D. Hence the four offsets are $0,0,2,-2$. With $x=b_j$ and $y=b_{j+2}$ the initial reading is $(x,x,y,1-y)$. That gives the earlier four tickets twice apiece. The equally funded variant gives each arm four units using the same residue rule.

After every 64th exchange give C three near and one outside, D one near and three outside. This is the fixed forward pulse. Reverse the splits for the inverse. Split two and two on both to hold. Thus C advances by $-2$ and D by $+2$ on a forward pulse, with A and B untouched. On C alone the pair of readings two contacts apart moves by $(x,y)\mapsto(1-y,x)$. This is a quarter turn at each matched origin.

For the four branches the first forward pulse instead gives $(x,1-y,y,x)$. Its distribution agrees with a left rotation of the original, but the actual left rotation would be $(x,y,1-y,x)$. **No origin matches that prediction.** For the individual operation the [local controllers](local.py) advance all four arms by their inferred lags. The [replay](check_local.py) checks the full return words before forming signs.

## One new sum

At the start of a purchase take the partner's last delivered date. Consecutive differences less one give the sum of its branch replies because the remaining receipt is from the buyer itself. The two orientations of the arm are tested separately. The template is eight earlier replies of the buyer's own first branch. The partner's two words are unknown rotations of the template.

* Seven consecutive sums distinguish all 36 unordered pairs of rotations including repetitions. Six distinguish only 28. The [enumeration](check_local.py) checks both orientations.
* Move only the first branch of each pair by two, at equal cost to holding the other. Subtract the previous sum from the later sum at the same residue. If the old first branch had payments $w_j$, the difference is $w_{j+2}-w_j$. Its eight rotations have 3, 4, 6, 7 and 8 distinct prefixes of lengths one through five.
* The earlier sums leave at most two orderings. Choose the first position where their predicted changes differ. Read **one** later sum there. If the candidates coincide, the ordering is immaterial. The original eight-difference decoder and this shorter calculation give the same controls and complete archived books.

This is a bound on comparisons. The measured controller still waits for the same 32 exchanges between probe and correction. The first post-probe sum it can consult in the shortened calculation starts at relative exchange 80.

## When a single extra reading is decisive

On the [two Z− openings](CALIBRATION.md) the entire ordinary word and all delivered marks at P agree through settlement when C and D are both held. On the local operation they agree through H receipt 64. At receipt 65 the delivered H dates are 117 for Z−− and 116 for Z−+. The first grant split is the same on both. All ordinary entries at P through that receipt agree. This is a retrospective comparison, verified on both geometries and orientations.

A separate phase diagnosis uses the X+ preparation with the original two-unit offsets. Write $r_j$ for H's date delivered to P on direct receipt $j$. At a control after $h$ exchanges read $r_{h+3}-r_{h+2}$. The initial archive with 64-contact spacing gave 1,1,3,3 for phases 0,1,2,3 after a control. The [new tests](probe.py) use 32-contact spacing. Run all 27 words of three forward, inverse or hold choices, then always turn forward once. P gets **11, 13, 33 or 31** from the last two controls and identifies the preceding phase. All 108 predictions agree across the two placements and both orientations. This decoder measures a particular controlled phase with the specified opening, without needing its partner's private branch records. No universal oscillator rate is inferred.
