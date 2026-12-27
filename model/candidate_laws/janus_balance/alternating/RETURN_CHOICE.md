# Can the reverse reading expose a hidden pair of answers?

**Yes, if the return probability is the same on each earlier pair when the last setting changes.** Keeping the two individual statistics fixed leaves an escape. The last setting can change which combinations of earlier answers return. The relevant control is a product of the two answers, available on the joint arm.

Experimental Janus Balance. Janus is the reference candidate and the final law is unknown. This follow-up replaces the [bounded response assumption](FORK.md) in one exclusion with a comparison on delivered records. It tests OPH-03, OPH-05 and OPH-09 on a communicating contact.

[Plan](RETURN_CHOICE_PLAN.md) · [Service](fork.py) · [Replay and readers](return_choice.py) · [Receipt](return_choice.json) · [Checks and alternative](test_return_choice.py)

## 1 · What is actually changed

Take 0 to 1 on 20 homes, and use every directed contact on 20 and 80. The opening, arm, first selector and label are as in the [first experiment](FORK.md). In the joint arm the earlier pulses give signs $s,c$. In the deferred arm only the requested label is resolved. Call the reported label $A$.

After reporting $A$, choose a fresh fair sign $y$. Apply the same update with the reverse turn and signed coefficients $r\eta,-ry\nu$ for outcome $r$, where $\eta=3/5$ and $\nu=4/5$. This groups the four joint branches by the relative sign of the two labels. Each group has total probability one half on every input, so either group defines a normalized instrument after doubling its weights. Its average is $L^*$ independently of $y$. Report the choice on port 1 for positive and 0 for negative. The product gives $r$. Challenge the result on the original port 4. Write $I=1$ for a negative final sign and zero otherwise.

The partner can check the final answer on its direct receipt at position 6. The test switches the choice at 4 while keeping all earlier books and its incoming reports fixed. This is a new choice after receiving the previous record. No version number is converted to elapsed time.

## 2a · A prediction from the opening alone

Use the [weighted rows](FORK.md) $U,W,C$ with $v=u_4$. For signed strengths $a,b$ the normalized continuing response is $(U+aW+bC)/w$ with $w=1+am+b(2p-1)$. Put $P=(d-m^2)/2=.2094427\ldots$.

The reverse branch on a unit vector $x$ has probability $(1+r(\eta M\cdot x-y\nu(2p-1)))/2$. Its weighted spatial part is $((1-ry\nu)L^*x+2ry\nu(1-p)x+r\eta M)/2$. Subtract the projection on $v$ from the branch probability and halve. This gives
$$
\Pr(r,I=1\mid a,b,y)=
\frac{[U-r\eta W-ry\nu C,U+aW+bC]}{4w}
=\frac{P}{2w}(1+r(a\eta+yb\nu)).
$$
The second equality uses orthogonality. When $a=s\eta,b=c\nu,y=sc,r=-s$, the mismatch probability vanishes. The two weak signs oppose and the two advance coefficients agree. Every such history must return the original axis with certainty.

For a first weak reading of strength $\alpha$ put $(a,b)=(A\alpha,0)$. For a first clock reading of strength $\beta$ put $(a,b)=(0,A\beta)$. These cover the single-label distributions obtained by summing out the other sign in the joint arm. The label probability $w/2$ cancels the denominator. The two predictions are $E[IAr]=P\alpha\eta$ for weak and $E[IAr]=Py\beta\nu$ for the clock at fixed $y$. Both have $E I=P$. The [replay](return_choice.py) computes the conditional final probabilities by this formula instead of propagating the retained vector.

## 2b · A limit that uses only signs

Let $X=1$ on a weak request and $X=y$ on a clock request. Score every launch by $H=I(2XAr-1)$. For the predictions above,
$$
E H=P(\alpha\eta+\beta\nu-1).
$$

Suppose both first answers are fixed, the selector is independent and neither the later answer nor the terminal verdict uses which sign was requested. Average first over that selector at fixed answers, later question, reply and verdict. Then
$$
E[H\mid s,c,y,r,I]=I((s+yc)r-1)\ \le\ yIsc=J .
$$
If the mismatch rate at each earlier pair is unchanged by $y$, then $E J=0$. Even equality of the two product-weighted mismatch means suffices. Thus $\alpha\eta+\beta\nu\le1$. This argument assumes no dimension, vector representation or bound on hidden memory. It applies to the two specified choices. Allowing every positive direction on the unit circle under the same invariance would recover the disk by maximizing the left side.

**Why the qualification matters.** A constant total mismatch rate at both settings cannot enforce the product condition. Take equal strength $\lambda=2/(1+13\sqrt5/25)=.924746\ldots$ from the earlier terminal test. A hidden pair can still fit every single-port table and all the separate reverse readings at that strength. Its prior product mean is $\lambda(1/\sqrt5+2p-1)-1$. Allocate product mass $yP(7\lambda/5-1)$ to mismatches and the remainder to agreements. This saturates the new bound with nonzero $E J$.

For verification, in each cell $(r,I)$ of mass $u$ let $f,g$ be the two specified signed masses. The allowable product mass spans $[|f+g|-u,u-|f-g|]$. These bounds follow by writing the four joint masses $(u+sf+cg+sc\,k)/4$ for product mass $k$. Sum the intervals over $r$ within each verdict. The [exact test](test_return_choice.py) verifies both allocations, including the same prior on every question. Any point of a sum of intervals splits into admissible cell masses. The resulting conditional tables given the prior pair implement a classical alternative. It needs no hidden answer about which sign was requested. With the extra invariance, the equal-strength ceiling for these two return settings is $5/7$. Zero product mass in each verdict attains it. This is a statement about the finite tables. The response vector condition of the earlier experiment is stronger.

### Full releases

Every one of 46,080 launches reached the final challenge. The settings and outcomes agreed at both ends. All 6,770 joint launches with the specified inverse signs returned the original direction on the sharp test. Each chart's first preparation gave identical books under three dispatch orders.

| Arm | Launches | Mismatch | Excess $H$ | Product $J$ |
| --- | ---: | ---: | ---: | ---: |
| Deferred | 23,157 | .2084 ± .0107 | .0802 ± .0428 | Unavailable |
| Joint | 22,923 | .2096 ± .0108 | .0028 ± .0431 | .0022 ± .0216 |

The [five simultaneous 95 percent intervals](RETURN_CHOICE_PLAN.md) assume independent indexed tickets. The forecast for $H$ is $.4P=.08378\ldots$ on the deferred arm and zero on the joint arm. The joint forecast for $J$ is zero. In the deferred arm a fixed-pair explanation would need $E J$ above .037 at this resolution. That arm never reveals both signs. The joint measurement of $J$ belongs to a different instrument. It cannot supply the missing observation in the deferred arm.

The service changes the comparison after a message and supplies its own settings. These results identify a cost of early commitment on this interface. They give no inference of physical duration or of correlations between isolated laboratories.

~~~sh
python -B -m model.candidate_laws.janus_balance.alternating.return_choice
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/alternating/test_return_choice.py
~~~
