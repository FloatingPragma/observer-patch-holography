# Can two endpoint readings recover an elapsed count?

**They separate four transfers from a mixture of two and eight with the same predicted intensity.** Of the single positive integer counts only four fits both bands. A mixture of three and five still fits. The [adaptive comparison](STOP.md) shows why even exact answers to both questions can be insufficient when the observer chooses when to ask.

[Plan](ELAPSED_PLAN.md) · [Reader](elapsed.py) · [Counts](elapsed.json) · [Checks](test_elapsed.py)

Experimental routed variant of alternating Janus Balance. Janus is the reference candidate and the final law is unknown. This is a measurement of active comparisons for OPH-09. It does not assign physical duration to a transfer.

## 1 · What is matched and what is withheld

Use the [routed service](ROUTED.md). Match a sharp source on the second page to an endpoint after $h$ more transfers along its route. Both the source and endpoint are checked against direct copies. The matching procedure sees the route and page numbers. The [scoring function](elapsed.py) sees only the source direction and the terminal orientation, kind of request, requested port and product. The sources are at the same orientation. The number to be read is $n=h-1$, the number of completed intervening updates.

## 2a · Two rates fixed by the rule

Let $m(p)=M\cdot u_p$ for the signed source direction $p$. Set

$$
\lambda=(3+\sqrt{33})/12,\qquad
\mu=\tfrac1{12}\sum_p |m(p)|=(1+\sqrt5)/10.
$$

On a weak question take the product. On a sharp one take $m(q)/\lambda$ for its signed answer $q$. Multiply either by the sign of $m(p)$ to get $U$. For $V$ take the endpoint orientation times 1 for weak and $-2$ for sharp.

The [two-component recursion](ROUTED.md) takes incoming means $(a,b)$ to $(a/2+b/3,a/2)$, with the type indicators included. The mean before applying the source sign is $a+b/(3\lambda)$. Since $\lambda^2=\lambda/2+1/6$, each further update multiplies this by $\lambda$. The source is formed by a uniform request so its absolute projection averages to $\mu$ regardless of its incoming response. The first transfer after it is weak. The type probabilities follow the same recursion with the factor $1/3$ replaced by one. The second score before orientation correction has multiplier $-1/2$. The alternating orientation removes the sign. Thus

$$
E[U\mid n]=\mu\lambda^n,\qquad E[V\mid n]=2^{-n}.
$$

These are two different mechanisms. One uses the measured sign and the other the policy of requesting a sharp question. They share the same history and need no statistical independence from each other.

## 2b · A count and an alternative history

If the transfer count is chosen independently of the records, put $X=\lambda^n$ and $\alpha=\log(1/2)/\log\lambda>1$. The readings give $E[X]$ and $E[X^\alpha]$. Exact equality of the latter with $E[X]^\alpha$ forces a constant count by strict convexity. This is a decay calculation. The [two-frequency theorem](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1711-L1722) concerns oscillations, which have different hypotheses.

Use weight $(\lambda^3-\lambda^7)/(\lambda-\lambda^7)$ on two transfers and the remainder on eight. This gives exactly the same intensity as four. All three endpoints have the same orientation. The [reader](elapsed.py) averages these two alternatives within each trajectory, keeping every trial.

| Transfers | Predicted intensity | Read intensity | Predicted type score | Read type score |
| ---: | ---: | ---: | ---: | ---: |
| 2 | .23582 | .23248 | .50000 | .51127 |
| 3 | .17184 | .16967 | .25000 | .25858 |
| 4 | .12522 | .12093 | .12500 | .12025 |
| 8 | .03531 | .02820 | .00781 | .01437 |
| 2 or 8 | .12522 | .11980 | .22852 | .23720 |

The [receipt](elapsed.json) covers 192 fresh 80-home releases and 22,894 eligible sources. Each row gives two weak counts, negative then positive after source alignment, then twelve signed sharp port counts with the same alignment. The last number is the type score sum. The simultaneous 95 percent radii for the ten means are .02288 for intensity and .03432 for type, rounded up. The full-book replay checks all active and copied messages and repeats the first booking under all orders.

The bounds use $|U|\le1$ and a range of three for $V$ at a fixed orientation. Every path uses disjoint indexed tickets. The mixture also has this range and uses the same paths. Only independence between trajectories under the ideal ticket assumption is needed.

The two type intervals at four and in the mixture are disjoint. The four-transfer type interval lies strictly between $1/16$ and $1/4$. Yet weights .45 and .55 on three and five transfers fit both four-transfer intervals with **no** weight on four. This is a comparison of the two means alone. The terminal orientation itself would distinguish the latter alternative.

These readings count active updates under the stated matching and selection procedure. They do not distinguish a longer wait from an immediate exchange with the same records, establish that a transfer follows a light ray, or compare the rates of independently moving clocks.
