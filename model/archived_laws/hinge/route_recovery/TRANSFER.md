# How much of a signed check does the wave carry?

[Hinge](../README.md) · [First readings](README.md) · [Two-repair plan](PAIR_PLAN.md) · [Four-input plan](BLOCK_PLAN.md)

**Both outputs of one weak check occur as signed responses of the Hinge wave.** The homes can recover a pair of numbers even if the output label is lost. The free wave gives this reader both outputs together. The separate [signed service](../SERVICE.md) supplies a rule for choosing. Reusing the same reader at the next interval fails. Hinge remains a candidate and the final law is open.

## 1 · Substrate

Number six homes around a corner in the direction of the ring. Put A on the link from 0 to 1 and B on the link from 3 to 4. Both are tree edges. The controller starts with settled signs and reverses A, B, both or neither in the opening. The repair restores exactly those edges, leaving one extra count at each touched home. Indeed the prescribed repair is the unique set of tree flips with that corner disagreement, by removing leaves. The wave always starts from the actual counts.

## 2a · Observer measurements

The intervening homes 2 and 5 each see one endpoint of A and one of B. Subtract the blank booking. For inputs $x,y$ equal to zero or one the first three changes at such a home D are $3(s_A x,s_B y,0)$ in the indicated lane order. The two signs are read from the blank incoming words. Put $r=s_A s_B$. The actual replies return across links of opposite sign. Dividing the second changes by three gives

$$
a=x-2ry,\qquad b=y-2rx.
$$

The third reply has magnitude $2\lvert s_A x+s_B y\rvert$ in these units. A alone gives 1 at A and B alone gives $-2r$ at A. Adding separate squared responses would predict 5. The joint input gives either 9 or 1. Reversing the sign frames of both homes of B interchanges the two responses. This change preserves the two input link signs and all votes. Only a relative sign has been changed. These are real signed responses.

If $e_i$ denotes the link from $i$ to $i+1$ and $V$ the corner vote, multiplying the four incoming signs gives $r_2 r_5=V e_0 e_3$. Thus equal input signs give complementary outputs on the flat control and matching outputs on literal Hinge. Opposite input signs interchange these predictions. [The first experiment](pairs.py) covered every sixfold corner on Levels 1 through 3 under both rules, with both choices of each relative sign and frame. The [paired readings](pairs.json) give 3,240 settings per rule and 72 further settings per rule with the other seed, order and rotations.

### What fixes the weight?

Assume one even weight $f$ of the signed change on each lane, positive away from zero with $f(0)=0$. Add across lanes and require a common gain $g$ for the measured input and output triples, both divided by three. Write $f_j=f(j)$. Compare the absolute changes.

| Input | Output | Implication |
|---|---|---|
| 1, 0, 0 | 1, 2, 2 | $2f_2=(g-1)f_1$ |
| 2, 0, 0 | 2, 4, 4 | $2f_4=(g-1)f_2$ |
| 1, 1, 0 with equal signs | 1, 1, 4 | $f_4=2(g-1)f_1$ |
| 1, 1, 0 with opposite signs | 3, 3, 0 | $f_3=g f_1$ |

The double input uses two other tree repairs at the same sender. Since $g>1$, eliminating $f_2,f_4$ gives $g=9$ and $f_j=j^2 f_1$ for $j=1,2,3,4$. This fixes the weight on the measured alphabet under the stated assumptions. It gives no rule for sampling a reply.

## 2b · Shared events

Use two rings on one screen. Group the first ring's inputs as 00 and 11 and the second's as 01 and 10. This assignment and the source and receiver addresses are part of the apparatus. Set the frame so that $V e_0e_3=-1$ in each ring. The opposite product on the first ring removes one of the two signs, as predicted.

At each D set $w=-r$. Exchange the return order and multiply by $w$. The recorded pair becomes

$$
w(b,a)=(2x+w y,2y+w x).
$$

On the four labels, in binary order, these two independent exchanges give $K_w=2I+wA$ with $A=X\otimes X$ and $X$ the two-label exchange. A permutation into pairs is enough to give this matrix. It does not show two physical quantum subsystems.

**Means alone.** Each D calibrates $r$ by multiplying its first mean changes on the two individual inputs. At each source endpoint use the change in the second mean less twice the change in its initial count. For an isolated A endpoint the second mean change is $3x-2ry$ by the [mean recurrence](README.md). Three two-step returns go back to itself and one path comes from B. The subtraction therefore gives $a$ directly, and likewise $b$.

The [addresses and receipts](blocks.json) specify the corners and all six homes of each ring in order. With ordinary priority at Level 1, corners 12 and 21 give the first non-touching pair. A path through home 8 connects different inputs in two steps. The first pairs on Levels 1 and 2 give 16 wrong scalar entries out of 128 per setting. The lane reader works there. Requiring disjoint closed one-step neighbourhoods removes this contamination. The first separated pair on Level 1 uses corners 12 and 23. On Level 3 both searches pick the same layout.

[All 24 separated settings](blocks.py) passed under two rules, two seeds and both tree orders at each of three levels. The four single inputs and the blank predicted all eleven joint inputs in each case. The four columns also reproduce all 81 signed differences in $\{-1,0,1\}^4$. Negative inputs here are differences of two actual runs. No coherent preparation of an arbitrary complex vector is assumed.

**Loss.** In units of squared input length the two selected outputs together have weight 10. The other lanes from the intervening homes have weight 8 in the same units. The whole second batch has weight 54 after division of all changes by three. Each input changes six initial words, and squared weight grows by nine twice. Thus the selected portion is $5/9$ at the intervening homes and $5/27$ of the whole wave change. Both totals include all signs. No missing lane is silently treated as a failed detection.

## What forces the weights?

This is a deduction from the [two-ring records](blocks.json). Consider the change of a packet from the blank. Suppose its weight depends only on the absolute change, is positive away from zero and vanishes at zero. Add the three lane weights at a home. Require the total in its replies, as delivered to the three neighbours, to be the incoming total times the same gain $g$ at every home and batch. This defines a class of accounting rules. The choice of class is an assumption.

Set the weight of 3 to one and call those of 6, 9 and 12 respectively $b,c,d$. The [reader](weights.py) finds all four comparisons in **each of the 24 separated settings**. It allows permutations and a common sign reversal on input. It uses the actual following deliveries for the last column of numbers.

| Batch | Incoming changes | Absolute reply changes | Required equality |
|---|---|---|---|
| 1 | 3, 0, 0 | 3, 6, 6 | $1+2b=g$ |
| 1 | 3, 3, 0 | 3, 3, 12 | $2+d=2g$ |
| 1 | 3, −3, 0 | 9, 9, 0 | $2c=2g$ |
| 2 | 6, 0, 0 | 6, 12, 12 | $b+2d=gb$ |

The first two give $d=4b$. The last then gives $g=9$ since $b>0$. Hence $(b,c,d)=(4,9,16)$. Squared change in units of three is forced on these magnitudes. It also works for arbitrary triplets since the scattering matrix has mutually orthogonal rows of squared length nine. Uniqueness beyond the tested magnitudes is a separate question.

## When does hiding a sign fix its odds?

Use the **share of the first ring** as a comparison. In the input count its fraction of the active inputs. In each output divide its selected weight by the selected weight on both rings. Both rings use the same calibration. This comparison never exchanges the rings and so commutes with the exchange inside each ring. It concerns selected returns. The other lanes are still counted in the loss test above.

For input $(1,1,1,0)$ the first ring has labels 0 and 3. Its initial share is $1/3$. The readouts in units of three are $(2,3,3,1)$ and $(2,1,1,-1)$. Their first-ring shares are $5/23$ and $5/7$. If a reader keeps just one sign on every trial, what fraction $p$ of plus replies would preserve the initial share on average when the sign is hidden?

$$
p\,\frac5{23}+(1-p)\,\frac57=\frac13
\quad\Longrightarrow\quad p=\frac{23}{30}.
$$

The same fraction follows for all four three-input preparations. Equal odds fail. For the other eleven nonblank binary preparations the two shares coincide with the initial share. Even the nine-to-one case below therefore leaves the odds free under this comparison. The [exact replay](blocks.py) tests both outcomes of this distinction using the packet returns.

This tests the distinction behind [compatible balance](../PROJECTION.md) on a different apparatus. Pooling **both** outputs preserves the share by addition, since each ring returns ten times its input weight across the two signs. Preserving it in a sequence of **single reported** outputs is an extra requirement. The wave has yet to supply those reports. No probability in the issued service has been inferred from observing a choice here.

## Can changing the other ring remove the ambiguity?

Yes, under one further condition which can be tested across preparations. **Fix the input on one ring. Switching the other ring on or off must preserve the first ring's mean contribution for each sign separately.** Apply the same rule with the rings exchanged. The selected words on either ring already stay unchanged under this switch in all 24 separated settings. A rule for keeping just one sign could break this independence.

Here is the proposed test. Count one unit per active input. On a trial that reports plus, allocate these units between the rings by their shares of the plus output. Count zero towards plus on a minus trial. Do the reverse for minus. Keep every trial. This normalization and the independence requirement are additional premises about a reader. They are testable with each sign frequency measured separately.

Let $n$ be the total number of active inputs, $n_i$ the number on ring $i$, and $s_i^\pm$ its two measured shares. Write $p$ for the unknown plus fraction with both rings active and $p_i$ for the fraction with only ring $i$ active. The requirement is

$$
n p s_i^+ = n_i p_i,\qquad
n(1-p)s_i^- = n_i(1-p_i).
$$

Adding them recovers the hidden-share constraint above. The four three-input runs thus fix $p=23/30$ without using a sign frequency. In the example the isolated single needs $3(23/30)(5/23)=1/2$. The isolated double needs $3(23/30)(18/23)/2=9/10$. Giving the double fair odds instead preserves its own hidden share, but its plus contribution drops from $9/5$ to 1 when the other ring is switched off.

The four runs cover every nonblank isolated input. With the isolated fractions known, the plus equation fixes all remaining joint fractions since the active shares are positive. [The solver](weights.py) checks both signs on both rings for all nine joint inputs. The unique solution on the fifteen nonblank inputs equals the normalized squared weights. Neither a probability table nor the memory rule enters the solver.

This gives a falsifier for a proposed mechanism that reports a single sign. A rule may give the right marginal on one preparation and fail after the other ring changes. The test makes no claim that the wave selects a sign or that the marked apparatus already obeys these equations.

## What error correction would mean here

**Measured recovery.** For inputs $(x,y,0,0)$ either recorded output is $(2x,2y,wy,wx)$. Even without $w$ the first two entries recover $x,y$. The [test](transfer.py) separately extends the measured matrices to complex inputs and checks the following identities. This extension is a calculation on the transfer.

For a two-label Pauli product $Q$ the matrix $K_w Q K_w$ equals $5Q+4wAQ$ if $A,Q$ commute and $3Q$ if they anticommute. This agrees on all sixteen basis elements with the separate [memory rule](../memory.py). The reader computes the transfer before consulting that rule.

If we **supply** the quantum channel on the selected outputs, their normalization is fixed by $\sum_w K_w^\dagger K_w=10I$. Forgetting the sign gives

$$
\mathcal E(\rho)=(4\rho+A\rho A)/5.
$$

On the code with first bit zero, the two errors $I,A$ have orthogonal images. If the first bit is one, flip the second, then discard the first. This restores all four logical matrix units. Equivalently, on the two designated columns, the Gram matrices for like signs are $5I$ and for unlike signs $3I$. The other two columns have the same property. Pairing 00 with 11 fails because an off-diagonal entry is nonzero.

This code is largest for exact correction of that channel. To recover all superpositions, a reversible decoding with an auxiliary output must leave that output independent of the logical input. For two orthogonal inputs purity of the restored states forces product outputs. Linearity on their sum forces equal auxiliary vectors, including the inaccessible sign register. Hence the sign probabilities must agree on every unit vector of the code. A subspace of dimension at least three intersects both two-dimensional eigenspaces of $A$. There the plus weights are 9 and 1, which differ. This bound concerns the mathematical channel. It makes no claim that Hinge implements quantum preparation, the sign selection, the recovery operation or protection against loss of the other lanes.

## Can the two receivers agree on one sign?

On the joint input $x=y=1$ the two output powers are in the ratio nine to one. If normalized power gave the odds, the two intervening homes would have to report plus on nine tenths of the trials. Test separate deterministic binary readers of their own first three incoming words on the blank and joint bookings. They have no communication or extra randomness. The controller tries all 64 choices of sign frame at their six neighbours equally, restoring the complementary condition by the frame at home 0 of the ring. This reference is supplied. The test makes no assumption that a natural distribution of openings has these frequencies.

The [six runs](reports.json) under both rules on Levels 1 through 3 each give 32 joint records, each twice. The six neighbours are distinct. Their frame changes can reverse the six incident signs independently. Restoring the product fixes one sign given the other five. The blank and the paired words reveal the three local signs and the two changed lanes. At each home their product $r$ on those two lanes leaves four possible private triples. At the other home the product is $-r$. For either value of $r$ all sixteen combinations occur.

On each four-by-four set an always agreeing pair must be constant. Otherwise one reading on the right would have to match two different answers on the left. There are exactly four such pairs of decision rules. The only possible plus fractions are zero, one half and one. Even a joint deterministic reader cannot give exactly nine tenths on 32 equally weighted inputs.

**A misleading success.** Let each reader report minus only if its first changed lane in address order and its unchanged lane are both negative. In each set that happens for one of its four triples. The two homes agree on plus 18 times and minus twice, with 12 disagreements. Keeping only agreements gives the desired ratio. This is the best possible retention in this test. To keep more than 20 at those odds requires 27 plus and three minus agreements. In any set containing a minus agreement, at most three rows and three columns can give plus, hence at most nine plus agreements. Even allowing all sixteen in the other set gives only 25.

[Exhaustive enumeration](reports.py) checks all $256^2$ pairs against the actual first words. Of these, 1,088 give nine to one among agreements with both signs present. Every one discards at least three eighths. This is a constraint on the specified first readers and equal frame weights. A later message, additional records, a different reference or a genuinely random choice changes the question. A replacement should predict all deliveries including disagreements and missed reports.

## Why the same reader cannot keep doing this

Keep the wave running unchanged. Apply the same signed exchange on batch four. For means take the fourth change less twice the second. Compare each four-column map against **every** $K_u K_v$ up to any common nonzero gain. There are zero matches for either reader in all listed settings. For example, on the separated Level 2 layout at seed 611003 with ordinary priority the lane map is $8I-5wA$. The mean map is $20I-21wA$ for literal Hinge and $4I-21wA$ for flat. [Regression controls](test_routes.py) also accept all genuine products with a negative scale.

There is a general obstruction for a fixed finite screen. Divide each wave step by three. The local matrix is a reflection and delivery a signed permutation. Any fixed cadence therefore gives an orthogonal matrix $U$. Let $d$ be its number of distinct complex eigenvalues. Take a fixed linear encoding $E$ and reader $R$. A fixed finite window of linear readings can be absorbed into $R$.

Suppose $RU^nE=c_n K_+^n$ on consecutive checks with arbitrary nonzero gains. On unit vectors in the plus and minus eigenspaces of $A$, the corresponding diagonal readings $a_n,b_n$ must obey $a_n=3^n b_n$. Each is a sum of powers of the eigenvalues of $U$. The difference $a_n-3^n b_n$ uses at most $2d$ distinct nonzero bases on the disjoint circles of radii one and three. If it vanishes on $2d$ consecutive indices, the Vandermonde matrix is invertible, so all coefficients vanish. This contradicts $b_n=c_n\ne0$. Exchanging eigenspaces proves the same bound for minus. Normalizing the wave only changes the allowed gains.

This rules out exact indefinite repetition by those fixed linear readers. A finite approximation, a growing register or a reader changed by a delivered outcome is outside the bound. The next distinguishing test is to record which alternative a home actually keeps, then predict another home's answer after a changed question from that record alone.
