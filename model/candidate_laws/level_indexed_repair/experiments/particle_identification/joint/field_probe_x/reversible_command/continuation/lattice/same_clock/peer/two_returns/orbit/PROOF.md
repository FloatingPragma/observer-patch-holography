# What fixes the phase and what could count as a clock?

## Two local counters suffice

Take a cut after F finishes its response. Let $q,t$ count excess units at F and Y, $i,k$ their next doors numbered from zero. Let $a,b$ be the indices of the doors F→Y and Y→F. For this calculation use the residue

$$
r = q+3t + i-3[a<i] + 3k-[b<k]\pmod 8 .
$$

An internal payment leaves r unchanged, as does paying outside. This follows by moving one unit and advancing the corresponding door. Wrapping the Y counter removes eight. Each paired input from P and D adds two. Thus the opening with q extra at F and $3z$ extra at Y starts at $q+9z$ modulo eight. Two units at F advance r by two and two at Y retard it by two.

This calculation uses the mechanism only to **predict** a reading. A payee need never inspect a hand. While P and D each pay once per group, Y first spends up to three excess units, then F does the same including the new inputs. Y can get back at most one unit. Once $t\le1$, it stays there. Positive q cannot grow, and falls whenever Y misses F. Y cannot keep paying F because two of its three doors lead elsewhere. Thus even for arbitrary finite initial excess, continued supply eventually brings the pair to $q=0,t\le1$. That set stays closed.

The [finite check](verify.py) maps the 18 possibilities in that set to ten, then eight. Each residue occurs exactly once in the last set, which maps onto itself. On these two placements **one, two and three consecutive pairs of answers distinguish three, six and eight cases respectively**. Thus three contacts determine the phase without an isolated probe. No assertion about the supply continuing forever is needed for the measured windows.

At most twelve groups clear the tested openings and at most four clear any tested single or double pulse on the orbit. The initial forecast for the eight answers at j = 9 failed on five of the 32 free openings. We retain the failures. At 663005 the failing $(z,q)$ were $(0,7),(1,6)$ and at 1727667 they were $(0,6),(1,5),(1,7)$. All starting four-group words from groups 13–16 fit. The first complete reference comparison uses j = 17 on free copies. The subsequent planned comparisons at 25, 41, 57 and 73 all survive. With $w=(3q_F+q_Y)/8$ assessed from the [block prices](../susceptibility/README.md), a grant shifts the phase by $3w$ cycles modulo one, since $3(3q_F+q_Y)=q_F+3q_Y\bmod 8$. Individual job bills can have a rounding remainder.

## What turns

At a four-group origin the two payees each miss one payment. In one sector the two omissions are two positions apart modulo four. The comparison always agrees and $L=-Z$. In the other sector the omissions are adjacent around the cycle. The comparison alternates two disagreements with two agreements, up to cyclic shift. The adjacent case occurs for odd r at 663005 and even r at 1727667. In both cases $N=LMR$.

The eight signed readings in the [older order](../../choice/trine/quarter/PROOF.md) are

$$
(Z,L,R,ZLR,M,ZLM,ZRM,N).
$$

For fixed Z, write three bits recording whether L, R and M differ from Z. With weights 1, 2, 4 these give the code v. It takes the successive values 6, 2, 1, 5 for the adjacent case starting at r = 1 or 0 respectively, and stays at 7 otherwise. Advancing one group maps $(a',b',c')$ to $(a'\oplus b'\oplus c',c',a')$. Two units at F have the same persistent effect after clearance. The two at Y implement its inverse. Restoration concerns these responses at matched origins. Spent grants and prior receipts remain recorded.

In the four pilot groups, write the missed positions as $(i_P,i_D)$ numbered from one. The four constant patterns have positions $(1,3),(2,4),(3,1),(4,2)$. A single unit at F makes their comparisons cycle. On **both** placements exactly the first two preserve the announced sign at the reference position. This derives the trigger by asking to set a constant signal moving whenever one such grant does so without changing that sign. All previously cycling openings continue unaided. The protocol was designed from the earlier runs and tested with a changed origin and FFYY order on fresh copies.

## Why the mixtures must differ

On the two equally counted Z signs, L and R each disagree with Z with probability $3/4$. Therefore

$$
P(L=R)\ge P(L\ne Z,\ R\ne Z)\ge 3/4+3/4-1=1/2 .
$$

On the two equally counted L signs, $P(L=R)=1/4$ directly from the measured trine. Whenever one record supplies all these answers jointly with those marginals, the two pools have total variation distance at least $1/4$. This experiment attains equality on the complete eight-sign vector. Additional records could separate them further. A common density with the same effects for every accessible comparison cannot describe both. Restricting access to single questions is a physical premise to justify.

## Which reference would rotate both preparations?

Even with only the single-question statistics, a proposed modular clock needs a reference. On the [conditional positive description](../../choice/trine/quarter/PROOF.md) each sharp axis A obeys $[\Omega,A]=0$ for the common balanced mixture. Its modular flow $\Omega^{is} A\Omega^{-is}$ fixes every axis on its support. It cannot generate the observed turn.

There is another tempting prescription. Use the two-dimensional fit and average each announced sign separately over four consecutive positions. Both transverse means vanish. In the Z basis the positive announcement gives $D_+=\operatorname{diag}(1/4,3/4)$, and the negative one gives $D_-=\operatorname{diag}(3/4,1/4)$. The replay counts **8 and 24** positive Z answers respectively in the two sets of 32 readings per placement. Each average is stationary under the proposed quarter turn.

But conjugation by $D^{is}$ multiplies the upper off-diagonal entry by $(D_{11}/D_{22})^{is}$. These multipliers are complex conjugates for every common real s. If one gives the required quarter turn the other gives its inverse. Both measured signs advance in the **same** direction. This excludes using each sign's own average with one fixed conversion. One separate biased reference could turn both, with an undetermined conversion between its population ratio and s. A particular reference or a larger algebra needs independent evidence. A [conditional energy test](../../choice/trine/quarter/turns/clock/README.md) gives another way to discriminate representations if one physical unitary and its energy are established.

## Testing a correlation clock

Use $W_j=(p_j-d_{j+2})^2$ at the time the second bit is available. Read groups 25–104 on the free and one-unit copies. Half the 64 histories have constant zero. The other 32 give rotations of 1100. With four equally weighted origins this latter scalar word is stationary and reversible under reading the word backwards. All four adjacent binary pairs occur once, just as for independent fair outputs. The recurrence $W_{j+2}=1-W_j$ predicts every later sample after the first four. These are retrospective checks on the measured sequences.

The centered covariance over four later origins is $C(k)=\cos(\pi k/2)/4$ through lag 68. In particular $C(2)=-1/4$. A stationary self-adjoint Euclidean transfer for this time-even scalar requires $C(2)=\|Tv\|^2\ge0$ for its centered vector v. The reversible diffusion interpretation fails even with hidden memory. The oscillation is compatible with ordinary periodic payments. No Euclidean excitation energy can be inferred by that route. See the [earlier two-branch control](../reflection/README.md).
