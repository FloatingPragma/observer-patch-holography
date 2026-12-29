# Six comparisons determine the Level 0 response

**2a, 2b · What can be proved without prescribing the signs of the six counters?** On the [measured Level 0 chart](README.md), let $q_u$ denote the increment of a sharp real reading for one grant at $u$. Two source values and four transfer differences determine all 38 such increments under the assumptions below. If the two standards have equal nonzero magnitude and the four differences vanish, **all 38 are integer multiples of the standard**. The proof permits either relative sign. The ordinary counts test this claim for a particular meter. Electrical identification would require the same comparisons in an independent electric experiment.

## What the detector must preserve

1. Each source has a repeatable increment, additive under concatenation. The same increments apply to the preparations being compared.
2. Preparations with identical cumulative counts at the six outlets and the same future compact payment responses have equal readings. A detector may combine these data nonlinearly. Absolute credit dates, payloads and historical order would be extra inputs.
3. The restored batches compose. This is a finite-law statement about arbitrary finite repetitions, or equivalent additivity over an ensemble of independent copies. The executable bank has a funding limit. The proof requires no enormous single execution.

Let $V_{ui}$ be the measured count at outlet $i$ divided by 6,480 on the restored batch at $u$. The measured future doors and holdings return to the opening on every batch. Repeating a batch reproduces its compact directional totals because a worker pays in cyclic order and only holdings and next doors determine legal issues. For clarity, if two complete legal clearings differed, take the first issue in one exceeding the other worker’s final count. At that worker all incoming counts so far are bounded by the other clearing’s incoming counts and its own issue count already matches the final count. With one resident remaining it cannot pay. Interchange the clearings for the reverse inequality.

Split any integer relation $n^T V=0$ into its positive and negative batches. The two resulting programs have identical six counts and compact futures. Thus $n^Tq=0$. Rational elimination on $V$ gives a basis of relations with integer coefficients after clearing denominators. Hence $q=Vg$ for some six real gains $g$. This conclusion concerns the increments. It does not impose a linear response on unrelated histories. The [checker](transport.py) also verifies every entry of $V$ against the independent chart solution $(3I-A)^{-1}$ restricted to the outlet columns, with $A$ the working adjacency.

## Four transfer tests and two predictions

Let $a=q_0$, $b=q_1$ and let $r$ list the differences $q_u-q_v$ on **0→3, 3→12, 1→4, 10→19** in that order. Each can be compared by paying once or giving the destination the same grant directly. Only the payer’s next task differs in the compact working preparation. Interpreting a local remaining reading as this difference requires conservation and matching contributions from everything else.

The matrix mapping $g$ to $(a,b,r)$ consists of the corresponding rows and row differences of $V$. Its determinant in outlet order 32 through 37 is $1/74649600$. The exact inverse gives two further relations on the same preparations.

$$
\begin{aligned}
q_{12}-q_{15}&=a-b-3r_1-r_2-2r_3-r_4,\\
q_{17}-q_{26}&=a-b+7r_1/3-2r_2-10r_3/3+3r_4.
\end{aligned}
$$

When $r=0$, the outlet gains alternate between $14a-13b$ and $14b-13a$. Every worker then has

$$
q_u=\frac{1+h_u}{2}a+\frac{1-h_u}{2}b,
$$

where $h$ is the independently calculated odd [signed table](SignedExits.lean). Thus the coefficients are integers. In units $a=1$, an equal-magnitude test permits $b=1$ (pooled) or $b=-1$ (signed). The two transfers each leave zero or each leave +2, respectively. The six links were selected after inspecting the flights. Treat the relations as predictions for a new electric measurement.

**Controls.** Dropping the magnitude comparison permits $b=1/2$ and gains $15/2,-6$ on every pair with all four differences zero. Even fixing $a=1,b=-1$, deleting any one of the four differences permits an exact half somewhere. The checker constructs all four witnesses. If $a,b$ are exact signed units and each difference has magnitude at most $\epsilon$, every single-source deviation from its predicted integer is at most $42\epsilon$ by the largest absolute row sum. Thus $\epsilon<1/84$ excludes exact halves for these individual sources. It cannot establish exact integers at finite precision or bound arbitrary sums without a size bound.

## Returning to the opening

Assume the bank’s reading is conserved through a completion with admitted gains $q$ and outgoing gains $g$, with a common reference when holdings and doors are restored. For any stopped cut with at least one resident per worker, prescribe zero to two issues at each worker to restore its opening door. Required grants are one minus current holdings plus prescribed issues minus prescribed incoming payments. If negative at a worker, add one complete turn there and recalculate.

This procedure terminates. The measured graph is symmetric on working contacts. The checked positive integer vector $z=6480(3I-A)^{-1}\mathbf{1}$ of full turns increases the required grants by 6,480 at every site. Some multiple therefore gives a feasible upper bound. A worker already at its bound cannot need a further turn, since its neighbours have prescribed at most their bounded totals. Each step strictly increases the number of prescribed turns.

Now fund the required grants and let the service clear freely. No worker can exceed its prescribed total by the same first-excess argument as above. If any issues remained undone, every worker with remaining issues would have exactly as many remaining incoming payments as remaining issues, since both the prescription and actual clearance leave one resident everywhere. No remaining issue can exit. In particular, following the last prescribed door of any unfinished worker leads to another unfinished worker. Those last doors are exactly the opening’s last issues, which the checked books show always lead to collection. This contradiction proves completion.

The stopped total equals the weighted exits during completion less the weighted added grants. For whole $q,g$ it is whole, without assuming that a local price was previously written on each door. A product compared with a matched blank that leaves the entire rest unchanged also has a whole difference if the same conserved reading separates across that comparison. A whole total by itself allows two half contributions. Establishing that each independently isolatable physical product admits such a comparison, and that its electric reading is the one measured, remains necessary.

[Completion algorithm and checks](completion.py) · [Native continuations](complete_native.py) · [115 comparisons](completed.json.gz) · [Independent work test](README.md#2a--can-the-work-of-a-further-probe-select-the-electric-reading)
