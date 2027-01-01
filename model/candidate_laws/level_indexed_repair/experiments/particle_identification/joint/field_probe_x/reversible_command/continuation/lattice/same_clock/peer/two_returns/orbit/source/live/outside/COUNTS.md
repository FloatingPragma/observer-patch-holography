# Which history can reveal the phase?

**2a and 2b · On the [same two-pulse releases](README.md).** The 16-group strips pass a test of equal marginal frequencies. The payees' full histories fail it. At the entrance to groups 45–60, attach just the count of all earlier receipts to each payee's strip. For 00 versus 10 the two sets of answers then become disjoint at each payee, for either parity on either placement. A smaller arithmetic test explains where the distinction comes from.

## Four counts suffice

Let $N_U(t)$ and $N_V(t)$ count receipts **from F** through group $t$ on the two payees' own clocks. Each can count from its opening. Over any four consecutive groups in a measured window form $A_U=\sum_t N_U(t)$ and likewise $A_V$. Let $e$ be 0 on the first placement and 1 on the second.

$$s=A_V-A_U+4e.$$

F spends cyclically in order Y,V,U, starting at Y on the first placement and at U on the second. The running difference $N_V-N_U+e$ is therefore either zero or one. It rises at U's omission and falls at V's. It spends exactly $s$ of the four groups at one. This proves the identity. In particular the **mean** separation is fixed by the two marginal mean counts, even without pairing individual trials. Changing that mean while preserving both complete local distributions is impossible in this regime with a fixed initial door.

For example, in groups 45–48 at the first placement the four even openings give

| Command | $A_U$ | $A_V$ | Separation |
|---|---|---|---:|
| 00 | 137, 140, 143, 146 | 139, 142, 145, 148 | 2 |
| 10 | 139, 142, 145, 148 | 140, 143, 146, 149 | 1 |

### Either payee can also read it alone

This stronger conclusion uses the leaf calibration. Write $B$ for extra units already spent by Y beyond the payments it received from F. During a cleared rotation Y spends the unit from F, if any, on the next group. Its only working door returns to F, at zero-based index $d=2$ or $0$ on the respective placements. F receives two units from P and D together and pays a third exactly when Y returns one. In the two-pulse test $B=0$. In either placement,

$$
 s=(A_U+B+e)\bmod 3
   =2(A_V+B-e)\bmod 3 .
$$

Here is the counting argument. Start the four groups with U's omission, at $r$. With two issues F misses U, then V, then Y in succession. A three-issue group leaves the next door unchanged. The three-issue group cannot follow a missed payment to Y. It follows U's omission if $s=2$ and V's if $s=1$. Thus at that return, Y's cumulative issue count is $N_Y(r)+B+(2-s)$, congruent to $d+1$ modulo three. Here $N_Y$ counts receipts from F. At U's omission $N_U(r)=N_Y(r)-1+e$. U receives on the next three groups, giving $A_U=4N_U(r)+6$ for the block starting at $r$. Sliding the block by one during the rotation changes this sum by three. This proves U's formula, and the difference identity gives V's.

The [replay](read.py) checks every four-group block, including the separate Y returns and F's intake and output counts. It also checks the observed residue identity over groups 37–58 on all [288 earlier histories](../../README.md). On 256 histories the leaf offset is zero modulo three. On the other 32, two extra units went to Y. Dropping this correction gives the wrong separation on **every** one of those 32. The joint difference identity never needs that correction.

## A limit on the quantum interpretation

W's click pattern and either payee's receipts can be read together on one release. A classical clock comparison already produces the change. There is a sharper test of whether the operation could be **only** a quantum phase between alternatives recorded by the payees.

Suppose two preparations on a common Hilbert space differ only by $T=P+e^{i\phi}(I-P)$ for a projection $P$. Use one fixed joint measurement. Let $E$ be the effect that W counts three clicks in a specified block of four. Suppose the first preparation gives that event with certainty, the second with probability zero, as in the two measured timing classes. For each unit vector $x$ in the support of the first density, positivity gives $Ex=x$ and $ETx=0$. Hence $\langle x,Tx\rangle=0$. The two terms in this scalar product can cancel only with equal branch weights and $e^{i\phi}=-1$.

Let $A$ be any yes/no effect that can be read jointly with W. Write it as the sum of the two joint effects, one bounded by $E$, one by $I-E$. The first kills $Tx$ and the second kills $x$. Consequently $\langle x,A Tx\rangle=0$. The two normalized branch vectors $(x+Tx)/\sqrt2$ and $(x-Tx)/\sqrt2$ then give **equal answers to every such question**. In particular $\|A-P\|\ge1/2$ since $\langle x,P Tx\rangle=1/2$. The bound is sharp for a fair coin effect.

Thus an exact phase-only explanation of this perfect four-comparison contrast cannot also treat a jointly readable payee question as a detector of those two branches. The four-comparison result concerns the full sequence as one experiment. It assumes neither independent shots nor that one click is certain. A quantum model with additional dynamics or different alternatives remains possible. The next discriminating experiment needs a choice between reading the alternatives and recombining them, with an independent check of what happens if an observer retains a perfect distinguishing record.
