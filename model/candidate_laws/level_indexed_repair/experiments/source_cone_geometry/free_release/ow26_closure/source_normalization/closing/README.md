# Can the blank buy the same future work as the source?

**2a and 2b · OW-26 · bounded Level 202.** Yes, for the joint comparison of every next job's price and destination. After the [three-site source](../../retained_source/README.md) is formed, exterior buyers pay **197 grants on the source and 200 on the blank**. Both arms make 4,181 ordinary payments. All next job prices and all next payees agree. An observer at 25 can then release one more unit and predict the same 18 transfers on both arms. A control with the same final holdings gives 106 transfers.

[Signed records on two collars](books.json.gz) · [Three prescriptions](turns.json) · [Acquisition and replay](check.py) · [Conditional pricing proof](Forcing.lean)

**Which clocks matter?** [Eight further purchases](series/README.md) settle all 64 choices of second-neighbour clocks when the four central readings are kept. [Repeating the substitution](series/REPEAT.md) exposes the assumption on how energy stored in the records can grow.

## What the observers match

Use the [earlier preparation](../README.md). Observer 2 pays its three neighbours once each before loading the common surroundings. Leave the three vacant on the blank. The earlier comparison recovered all three units of work but still left 31 different next payees after matching the holdings. Here the buyers act only at contact depths six and seven from 2, with one budget admitted at once per arm. No payment reaches a collector.

Use the [measured blank survey](../../retained_source/shell_balance/ADDRESS_PLAN.md). At clearance a home needs one or two new units to pay its next job. Count how many of three grants it issues before any neighbour responds. The count is three or two respectively. Four grants expose the complete payee cycle in either case. Starting with these 319 calibrations, the reader matches each new issue to the reciprocal receipt by direction and ordinal. Apply credits plus grants less debits to update the job price and advance the cycle once per debit. Every active home is covered. Unchanged homes start with the same preparation outside the three source sites. Both traversals agree on each collar. Four receiver lists on the narrow collar have fewer incoming slots. After matching physical payer identities the two collars give the same words.

| Prescription | Grants on paid source | Grants on blank | Payments on paid source | Payments on blank | Payments on a further grant at 2, either arm |
|---|---:|---:|---:|---:|---:|
| `same` | 197 | 200 | 4,181 | 4,181 | 45 |
| `short` | 134 | 137 | 1,953 | 1,719 | 33 |
| `other` | 151 | 154 | 2,587 | 2,593 | 42 |

Each row reaches its own matched pair. Counts exclude formation. No minimum over all purchases is claimed. To reach the same holdings as the funded source without losses, the blank must receive three more units by conservation. The measured difference in next payees also vanishes on every row.

## How to construct the comparison

Let $d$ count the three deposits and $c_v$ be a proposed difference in complete turns at payer $v$, paid arm minus blank. For the 47 interior homes followed by the 21 rim homes, each group sorted by physical name, use the integers in `turns.json`. Extend by zero elsewhere. The difference of outside grants needed is

$$g_v=3c_v-\sum_{u\ \mathrm{paying}\ v} c_u-d_v.$$

Give the positive part to the source arm and the negative part with sign reversed to the blank. The replay checks that $g$ vanishes inside and reconstructs the two orders. The equations admit integer solutions by successive elimination. Start with all exterior sites known. If a known payer has one unknown neighbour, its column has just one uneliminated interior entry, $-1$. Record that pivot and include the neighbour. These pivots give a triangular minor with unit diagonal up to sign. Free integer choices adjust the budgets. We selected short vectors and one with zero sum of turns. **A solution of the equations alone need not be legal.** The signed books separately verify actual settlement with these issue differences on every row.

## Fresh releases and a control

With one surplus admitted at clearance, only the last recipient can next be enabled. At each step its measured ability to pay and its next payee determine the next payment or the end. The same next jobs predict the same entire payment path by induction. For several grants the [least-action argument](../../retained_source/shell_balance/Balance.lean) gives equal issue counts for a common budget on this working comparison. The separate journals can still differ.

After observing the 45 transfers on the first row, test a new grant at 7 or separately at 25 on fresh copies. For a control move one of the blank's 200 grants from 16 to 48. This retains every job price and changes ten next payees. The independent reader stages each original budget one unit at a time using the survey alone, then predicts the further payments. Native service admits the original budget together.

| New caller | Source and blank | Moved bid | Last recipient in all three, by suffix |
|---|---:|---:|---|
| 7 | 33 | 33 | …364218 |
| 25 | 18 | 106 | …576117 |

Both new callers give identical ordered payments on the original two arms as predicted. On the moved bid the grant at 2 gives 80 transfers. The equal terminal address at 25 alone would miss the difference.

## Where the clocks still differ

Include the original donor payments on each observer's receipt clock. On the first row observer 2 has received 37 versus 34 payments, observer 7 also 37 versus 34, and 48 has received 26 versus 27. All 47 interior clocks agree modulo three. This follows from equal final holdings, whole-turn issue differences including the donor, and grants differing only by a multiple of three inside. **Twenty-eight exterior clocks disagree modulo three.**

On the further 45 transfers from 2, compare each payer's receipt count at dispatch and each payee's at receipt, modulo three. Both phases agree on 34 transfers, just the payer on five, just the receiver on five, and neither on one. The fresh words match, so each observer's earlier offset persists. These readings do not identify elapsed time.

**Can all the phases also agree?** [A second purchase](phase/README.md) matches every phase. It costs a difference of at least six payments on the tested aperture. One receiver can still distinguish the trials on its third receipt.

## What this buys for the source budget

Let $W$ be any work reading determined by the joint next jobs, allowing interactions among the homes. If each exterior grant adds the same calibrated $E$ on these paths, with ordinary transfers conserving the total, then the common endpoint gives $W_{\rm source}-W_{\rm blank}=3E$. The argument needs no decomposition into independent home and ready-door energies.

Even a common extra cost per transfer cancels on the first row. Allow separate constant costs $p,q$ on the two sender lanes. For initial difference $D$ and lane payment differences $x,y$ the balance is $D=3E+xp+yq$. The rows give $(-15,15),(123,111),(-24,18)$ respectively. Subtract the first from each of the others. The determinant is 1,278, so $p=q=0$ within this model. With allowance for variable costs, write the residual of each arm's entire budget separately. An error at most $\epsilon$ per grant and $\delta$ per ordinary payment on the short row bounds $|D-3E|$ by $271\epsilon+3672\delta$.

**Why a universal exterior price would propagate.** Use settled working comparisons on the [ordinary service](../../../../../../SPEC.md), including collector totals as needed. Write $A_v$ for adding one grant at $v$ and settling. From any such comparison four grants at $v$ permit three immediate ordinary payments even at a vacancy. They return the payer to its original door. For payees $i,j,k$ the remaining working problem is one grant each at $v,i,j,k$. The [same-budget theorem](../../retained_source/shell_balance/Balance.lean) permits staging in any order. Thus $A_v^4=A_v A_j A_k A_i$ on those comparisons. If grants at $v,j,k$ always increment the reading by the same cancellable step, so must one at $i$. The replay checks the inward steps on the measured doors. Starting at depths six and seven, they add 13, 10, 12, 8, 3 and 1 homes. All three deposits are reached by the fifth step. [The Lean theorem](Forcing.lean) proves propagation given the turn identity and the uniform exterior step. The direct matched purchases above require only their own budgets.

**A limit from observer 2's own record.** At settlement let $s_2$ be two minus the grants needed for 2's next issue. Let $I_2$ and $C_2$ be its lifetime issues and receipts, including formation. The local quantity $H=s_2+I_2-C_2$ survives every ordinary payment and every grant elsewhere. An issue lowers $s_2$ by one and raises $I_2$ by one. A receipt raises $s_2$ and $C_2$ together. The common priming grant gives $H=1$. After closing on the first row, the source gives $1+40-37=4$ and the blank $1+34-34=1$. Their difference of three persists on all three rows and after the common follow-ups.

Consequently $W+\alpha H$ has the same exterior increments and conserves through the same payments, yet assigns the source an excess of $3E+3\alpha$. This is a rival reading of the histories. Its extra term has no established physical price. It lies outside the joint next-job comparison and shows precisely why matching the jobs leaves record energy open. A grant at 2 paired with a separately calibrated local energy measurement would test the extra increment $\alpha$.

The physical transfer price and any energy associated with records beyond the working comparison remain to calibrate. In [the static source budget](../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SourceWeighing.lean) this addresses the work term. Uncovered energy, support stresses and the field correction are separate. The [exterior balance for inward fall](../../../BALANCES.md) still requires the physical source and geometric hypotheses on this preparation.

Run `python3 -IBS check.py` here for the signed reader. Use `python3 -IB check.py --acquire` in the reference environment for both collars and both traversals. From the repository's Lean directory run `lean /absolute/path/to/closing/Forcing.lean` with the pinned compiler. The file uses only Std and is checked separately from the Python replay.
