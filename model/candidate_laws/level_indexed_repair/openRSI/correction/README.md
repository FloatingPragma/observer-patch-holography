# Can a local repair stop, forget the order of its updates and still remove errors?

**2 January 2027 · Conditional theorem, standard mathematics.**

Many stations stand on a grid that closes up at its borders. Each of them holds one bit. Most bits have the right value and a few are wrong. A station sees its four nearest neighbours and has a memory with a few states. No common clock tells the stations when to act. All memories start in the same state, each station acts again and again, and its updates are free of errors. Can they agree on the right value, come to rest, and reach the same end for every order in which they act? Yes, if the errors are rare. On an $n\times n$ grid with $n\ge3$ a rule with seven states per cell stops for every pattern of bits, and the end is the same for every order. It corrects every pattern with fewer than $n$ wrong bits.

**Example.** Take $n=4$, so there are 16 cells. The right bit is 1. Ada holds a right bit. Her northern and eastern neighbours hold wrong bits, and the other 13 bits are right. If the two wrong cells act first, they give up their bits and take the 1 of the cells to their north. Ada then copies a 1, and her memory changes 3 times in all. If Ada acts first, she finds no support, gives up her own right bit and copies the wrong 0 from the north. Later this 0 is withdrawn, and she copies a 1 after 6 changes in all. In both orders the same 13 cells keep their bits at the end, the same three cells hold a copy of 1, and all 16 cells read 1.

**For the teams.** With this rule an observer who knows the bits can compute the final reading of every cell without knowing the order of the updates. Two observers who have seen different orders can disagree on how a cell got there. A second rule with more memory also gives each cell the same sequence of states in every order. There is a limit as well. For every rule with constant memory that corrects rare errors of both kinds in every order, the number of times that a cell can change its reading has no bound that holds for all $n$. So no fixed number of changes shows on all grids that a reading is final. These statements concern a grid of cells with the rules below. They make no claim about level-indexed repair, which is compared at the end.

Complete proofs are in [PROOFS.md](PROOFS.md).

## What the observers record and compare

**Cells.** The cells form an $n\times n$ grid with periodic boundaries, that is, a torus, and $n\ge3$. The cell $x=(i,j)$ has the northern neighbour $N(x)=(i+1,j)$, the southern neighbour $S(x)=(i-1,j)$, the eastern neighbour $E(x)=(i,j+1)$ and the western neighbour $W(x)=(i,j-1)$, with indices modulo $n$. Cells with the same $i$ form a *row*, and cells with the same $j$ form a *column*.

**Bits and memories.** Every cell holds a bit $v(x)\in\lbrace0,1\rbrace$ that never changes. These bits are the input, and some of them may be wrong. In addition the cell has a *memory* $s(x)$ with values in a finite set. All memories have the same given value at the start. The updates are free of errors.

**Memory rule.** A *memory rule* consists of a radius $r$, the set of memory states with its starting value, an update function and a reading function. An *update* of $x$ replaces $s(x)$ by the value of the update function. This value depends on the bits and memories of the cells whose horizontal and vertical distances from $x$ are at most $r$. The *reading* of $x$ is a bit that depends on $v(x)$ and $s(x)$. The rule is the same for all cells and for all $n > 2r$.

**Schedules.** A *schedule* is an infinite sequence of sets of cells in which every cell occurs infinitely often. In each step all cells of the current set are updated at the same time, each from the states before the step. If every set consists of all cells, the run is called *synchronous*. A run *stops* if the memories change only finitely often.

**What is asked of a rule.**

* **(A)** For every $n > 2r$ and every bit pattern, every run stops, and the final memories are the same for all schedules.
* **(B)** There is a $p_0 > 0$ such that the following holds for $b\in\lbrace0,1\rbrace$ and $0 < p < p_0$. If each bit differs from $b$ independently with probability $p$, then the probability that the pattern has the following property tends to one as $n\to\infty$. Under every schedule all cells read $b$ from some time on.

If the rule has the property (A), the last sentence says that every cell reads $b$ at the end.

### The six-state rule

The six memory states are *live*, *idle*, *copy 0*, *copy 1*, *cancel* and *cancel′*. All cells are live at the start. A cell that is not live is *dead*. A cell in state cancel or cancel′ is *cancelling*. An update of $x$ changes its state in the following cases only.

| State of $x$ | Condition | New state |
|---|---|---|
| live | neither $N(x)$ nor $E(x)$ is live with the bit $v(x)$ | cancel |
| idle | $N(x)$ is live | copy $v(N(x))$ |
| idle | $N(x)$ is copy $c$ | copy $c$ |
| copy $c$ | $N(x)$ is cancelling | cancel′ |
| cancelling | $S(x)$ is not copy 0, copy 1 or cancel′ | idle |

A live cell reads its own bit, a cell in state copy $c$ reads $c$, and all other cells read 0. The bit of a cell is used only as long as the cell is live. So the rule is the same as a cellular automaton with the seven states live 0, live 1, idle, copy 0, copy 1, cancel and cancel′.

Two processes run together. A live cell trusts its bit as long as its northern or eastern neighbour is live with the same bit. Small islands of errors lose their northeastern cells first and disappear. A dead cell reports the bit of the nearest live cell to its north, and the report travels south along the column. If the source of a report dies, the report is withdrawn from north to south, and the cells are released from south to north. The last line of the table enforces this order of release. Without it an old report can run around a column without live cells forever, ahead of its own withdrawal. This happens already for $n=3$.

**Persistent cells.** A cell is *persistent* if an endless path of steps to the north or to the east starts at this cell and runs only through cells with the same bit. The path may return to cells that it has visited before. Whether a cell is persistent depends only on the bits.

**Oriented site percolation.** Each cell of the infinite grid $\mathbb Z^2$ is open independently with probability $q$, and one follows paths of open cells with steps to the north or east. There is a critical value $q_c$. The probability that a given cell starts an endless path of open cells is zero for $q < q_c$ and positive for $q > q_c$. It is proved that $2/3\le q_c\le3/4$ ([Bishir](https://doi.org/10.1111/j.2517-6161.1963.tb00523.x), [Liggett](https://doi.org/10.1214/aoap/1177004698)), and numerical work gives $q_c=0.705485(5)$ ([Jensen and Guttmann](https://doi.org/10.1088/0305-4470/28/17/015)).

## Theorems

**Theorem 1 (the end is a function of the bits).** Let $n\ge3$, and run the six-state rule on any bit pattern under any schedule. Each cell changes its memory at most $3n-1$ times. The final memories do not depend on the schedule. At the end the persistent cells are live and all other cells are dead. A dead cell whose column contains a persistent cell is a copy of the bit of the first persistent cell to its north. All cells of a column without persistent cells are idle. For every $n\ge3$ there are a bit pattern, a schedule and a cell that changes its memory exactly $3n-1$ times.

**Theorem 2 (which errors are corrected).** Let $b$ be a bit, and run the six-state rule on the $n\times n$ torus with $n\ge3$ under any schedule.

* (a) If fewer than $n$ bits of the pattern differ from $b$, every cell reads $b$ at the end.
* (b) If each bit differs from $b$ independently with probability $p$, then every cell reads $b$ at the end with probability at least

```math
1-2n^2\,(81p)^{n/4},
```

which tends to one as $n\to\infty$ if $p < 1/81$.

The number $n$ in part (a) is the best possible for this rule. If all bits of one row are wrong, these cells are persistent and keep their wrong reading. The same example shows that the probability of failure in part (b) is at least $p^n$. For $n=100$ and $p=10^{-3}$ the bound gives a probability of failure below $2\cdot10^{-23}$. Theorems 1 and 2 show that the six-state rule has the properties (A) and (B).

**Theorem 3 (the exact threshold).** Let each bit be 1 independently with probability $d$, and run the six-state rule on the $n\times n$ torus under any schedule. If $d < q_c$, the probability that every cell reads 0 at the end tends to one as $n\to\infty$. If $d > q_c$, the probability that every cell reads 1 at the end tends to one.

The theorem says nothing about $d=q_c$. Independent errors of probability $p$ are corrected for $b=1$ if $p < 1-q_c\approx0.2945$ and for $b=0$ if $p < q_c$. So the rule has the property (B) with $p_0=1-q_c\ge1/4$, and with no larger $p_0$. The two values are treated differently because an idle cell reads 0. In particular the six-state rule is no majority rule. A random pattern with 60 percent ones leads to the reading 0 in all cells, with probability tending to one.

**Theorem 4 (one history for every order).** Let $F$ be a memory rule with $q$ states in which the update of a cell depends only on the cell and its four neighbours. Suppose that the synchronous run of $F$ stops for every $n\ge3$ and every bit pattern. Then there is a memory rule with at most $3q^2$ states for which every run stops, every cell goes through the same sequence of memories in all schedules, and every cell has the same final reading as in the synchronous run of $F$. If $F$ is the six-state rule, 39 states suffice.

The equal histories have a price. Each cell now changes as often as the synchronous run has steps. For the six-state rule this number can be of order $n^2$, and the bound $3n-1$ of Theorem 1 does not apply.

**Proposition 1 (rules whose memories do not come to rest).** Let $F$ be a memory rule with $q$ states in which the update of a cell depends only on the cell and its four neighbours. Suppose that in the synchronous run of $F$ the reading of each cell is constant from some time on, for every $n\ge3$ and every bit pattern. Then there is a memory rule with at most $6q^4$ states for which every run stops, every cell goes through the same sequence of memories in all schedules, and every cell ends with the reading at which it settles in the synchronous run of $F$.

**Corollary 2 (exact majority).** There is a memory rule for which every run stops, every cell goes through the same sequence of memories in all schedules, and at the end all cells read 1 if at least half of the bits are 1 and all cells read 0 otherwise. The update of a cell depends only on its own bit and memory and on how many of its four neighbours have each pair of bit and memory.

This rule has the property (A) and, by the law of large numbers, the property (B) with $p_0=1/2$. Its number of states is constant and very large.

**Theorem 5 (cells must be able to change often).** Suppose that a memory rule has the property (B). Then for every $k$ there is an $n_k$ such that for every $n\ge n_k$ there are a bit pattern on the $n\times n$ torus, a schedule and a cell that changes its reading at least $k$ times.

**Corollary 1.** No memory rule in which the number of changes of a cell is bounded by a constant independent of $n$ has the property (B). In particular, no rule whose memories move only forward along a finite order has it.

Property (A) is not needed in Theorem 5, and the proof uses (B) only for schedules that update one cell at a time. It is essential that (B) speaks of both values of $b$. A rule under which all cells always read 0 satisfies the condition for $b=0$ without any change.

**Two limits.** Errors occur only in the input bits here, and the memories are updated without error. All memories also need the common starting state. If a column without live cells were filled with copies of 1, nothing in it would ever change. So the six-state rule does not recover from arbitrary memories. Automata that do so are studied by [Hongu and Hagiya](https://doi.org/10.25088/ComplexSystems.30.2.159).

## What one observer can predict for another

*From the bits to the end.* An observer who knows all $n^2$ bits finds the persistent cells by striking out, again and again, every cell without a remaining northern or eastern neighbour of the same bit. Theorem 1 then gives the final memory of every cell. This prediction needs no knowledge of the schedule.

*From a count of errors to the end.* If it is only known that fewer than $n$ bits differ from $b$, Theorem 2(a) predicts that every cell reads $b$ at the end.

*From one book to another.* With the rule of Theorem 4 the list of the successive memories of a cell is the same for all schedules. An observer who knows the bits can write down the whole list of any cell in advance. The order of events in two different cells remains free as far as the rule permits it.

*A limit.* Take any rule with constant memory and the property (B), and any number $k$. By Theorem 5 there are runs on all large tori in which a cell has changed its reading $k-1$ times and still changes it again.

## How the proofs work

**Theorem 1** ([proof](PROOFS.md#proof-of-theorem-1)). A persistent cell always keeps a live neighbour with its bit, and every other cell dies sooner or later. So the set of live cells at the end is known. A column never consists only of copies and withdrawals, since a cell that enters this group needs a live cell or a copy to its north. Every withdrawal at a cell can be traced north to one dead cell of the same column, its origin. Each origin causes at most one withdrawal at each cell, because the cell to the north stays cancelling as long as the withdrawal of this origin passes. This bounds the number of changes, and the final copies follow by going north along the column.

**Theorem 2** ([proof](PROOFS.md#proof-of-theorem-2)). For part (a), some row has no wrong cell, so all its cells persist, and a wrong persistent cell would need $n$ wrong cells on its path. For part (b), a column without a persistent right cell lies in a finite dead region of the plane. Inside every edge of its contour that faces north or east there is a wrong cell. An arc of $n$ consecutive edges contains at least $n/4$ different wrong cells. Counting the arcs gives the bound.

**Theorem 3** ([proof](PROOFS.md#proof-of-theorem-3)). Below $q_c$ long paths of ones are exponentially rare. Above $q_c$ there are paths of ones that lean to the north and paths that lean to the east. Eight of them, taken in turn, cross and close up to a path around the torus that meets every column. The proof takes two facts on long paths from the literature.

**Theorem 4** ([proof](PROOFS.md#proof-of-theorem-4)). Each cell stores its present state, its previous state and a clock that counts modulo three. It waits for neighbours that are behind and uses the previous state of neighbours that are ahead. This is a known scheme whose clocks run forever. Here a cell advances its clock only if its own state changes or a neighbour is already ahead. Then all clocks stop at the step at which the synchronous run stops.

**Proposition 1 and Corollary 2** ([proof](PROOFS.md#rules-that-do-not-stop)). Each cell runs a fast and a slow copy of $F$, and the slow copy makes every second step only. A synchronous run on a finite torus becomes periodic, so at some time both copies show the same pattern everywhere. Each cell stops when its own two copies agree at an odd step and no neighbour is ahead. All cells then stop at the same step of the synchronous run, and the pattern at this step occurs again and again in the run of $F$. The corollary applies this to a known automaton for the exact majority. It relies on two published theorems. The construction of the automaton is used with one change, which is described with the proof.

**Theorem 5** ([proof](PROOFS.md#proof-of-theorem-5)). Suppose that a run on a small torus makes a cell change its reading $k$ times and ends with the reading $c$. Put many copies of this small pattern into a block of a much larger torus whose bits are mostly $1-c$. Deep inside the block the same run can be repeated. Such a block occurs somewhere with probability close to one, and by (B) the cell must read $1-c$ in the end. This is one more change.

## What was known before

**Error correction by local rules.** [Bušić, Fatès, Mairesse and Marcovici](https://doi.org/10.1214/EJP.v18-2325) show that Toom's rule (Toom 1980), started from independent random cells on the infinite grid, converges to the right uniform pattern for every error probability below one half. They also classify the density on the infinite grid with a two-state rule that updates cells at random times. [Fatès, Marcovici and Taati](https://doi.org/10.3233/FI-222103) show that a deterministic synchronous rule that removes every finite set of errors in linear time also corrects independent errors of low density. Toom's rule also keeps a bit safe for a long time while new errors occur at every step. Here errors occur only in the input.

**Exact majority in every order.** [Czerner, Guttenberg, Helfrich and Esparza](https://arxiv.org/abs/2102.11630) construct finite automata for networks with a bounded number of neighbours that report the exact majority from some time on, for every order of single updates. Their memories need not come to rest. [Esparza and Reiter](https://arxiv.org/abs/2007.03291) give an equivalent automaton for updates of several cells at once. So constant memory was known to suffice for (B). Lemma 3.1 of the first paper also uses the method of the proof of Theorem 5, for automata in which a cell may decide only once. The number of output changes of majority algorithms has been studied by [Kutten and Masuzawa](https://doi.org/10.1007/978-3-540-75142-7_27).

**Order of updates.** Order independence often follows from commuting updates ([Gács](https://arxiv.org/abs/cs/0101026)). For elementary cellular automata the rules whose periodic states do not depend on the order are classified by [Macauley, McCammond and Mortveit](https://arxiv.org/abs/0707.2360). The clock modulo three with the present and the previous state goes back to the 1970s ([Gács](https://arxiv.org/abs/cs/0101026), [Nehaniv](https://doi.org/10.1142/S0218196704002043)). [Baburin and others](https://doi.org/10.4230/LIPIcs.MFCS.2025.11) need only $4q$ states if the runs do not have to stop. [Devismes and others](https://arxiv.org/abs/2307.06635) stop the clocks by the condition used in Theorem 4. In their construction a cell stores its whole history, and it also recovers from arbitrary memories. [Lake](https://arxiv.org/abs/2506.03266) has a decoder for quantum codes with local clocks and a slowly growing memory. Two copies with different speeds are a known way to find cycles (Knuth, The Art of Computer Programming, volume 2, Section 3.1, Exercise 6).

**Withdrawal with release.** A wave with a release that runs back is known in distributed computing as propagation of information with feedback, see [Devismes, Ilcinkas and Johnen](https://doi.org/10.23638/DMTCS-19-3-14).

**Percolation.** The right cells survive in the same way as in an automaton studied by [Schonmann](https://doi.org/10.1214/aop/1176989923), whose threshold on the infinite grid is $1-q_c$ too. The count of contours and the constant $1/81$ are those of [Durrett](https://doi.org/10.1214/aop/1176993140). The two facts on long paths are taken from [Hartarsky and Szabó](https://arxiv.org/abs/2103.15621). The first of them goes back to [Aizenman and Barsky](https://doi.org/10.1007/BF01212322) and, independently, to Menshikov.

**Bounded change.** Automata whose states can only move forward along a finite order are called freezing, and those with a bounded number of changes per cell are called bounded-change automata, see [Ollinger and Theyssier](https://doi.org/10.46298/dmtcs.5734).

## What it says about level-indexed repair

No measurement on the law enters this note, and no theorem above applies to the law. Nothing here shows that level-indexed repair corrects errors. The comparison below uses the [specification](../../SPEC.md).

**What the two rules share.**

* *Local updates.* A payment uses the holding and the hand of one register and one contact. It changes this register and the payee. An update here uses a cell and its neighbours and changes this cell only.
* *A repair that stops.* With finite funding the payments come to rest on the admitted graphs, by the argument with the collectors in the specification. The rules of Theorems 1 and 4 stop for every pattern.
* *An end that does not depend on the order.* For the law this holds for the holdings, the hands and the number of payments through each door when no payment is possible any more, on a fixed graph with the same opening and the same total of added units at each register. The proof is in [RULE.md](../../RULE.md) under "Stop" and "Memory allocation", and the property is known for abelian networks ([Bond and Levine](https://arxiv.org/abs/1309.3445), Lemma 4.4). It does not fix the order of the payments, the labels or the records. For the six-state rule the end is the same for every memory.

**What they do not share.**

* *What is corrected.* Each cell here holds a bit, and one of the two values is the right one. The law moves units, joins sets of labels and copies pages. Its specification assigns no right value to a register, and the comparison of two originals detects a difference without removing it.
* *The part of the record that is fixed.* The law serves the two lanes in turn with fixed priorities. Then every order of the independent work within a half-service gives the same complete history, as shown in [RULE.md](../../RULE.md). If the payments are made in another order, the order of the entries in a notebook can change, and so can the source masks. Let X and Y hold two units each and different labels. X pays Y, and the next two doors of Y lead to Z and W, which have no label and no unit. If Y pays Z before the unit of X arrives, Z learns the label of Y only. If X pays first, Z learns both labels. The holdings at the end are one unit each in both cases. By the specification the receiver priority can also change the agreed first copies. Under the rule of Theorem 4 every cell has one history for all orders.
* *The kind of memory.* The number of states of a cell here is the same for all sizes of the torus. A register of the law has an integer holding, a clock and a notebook that grows with every entry. Theorem 5 and Corollary 1 concern constant memory.
* *The shape of the network.* The cells form a torus, and every cell tells north from east. The homes of the law lie on a triangulated sphere or on a bounded patch of it, with two lanes, three doors for each working register and collectors. Persistent cells use paths that close around the torus. The proofs use this shape.

**The reading that would be needed.** To use Theorem 2 or 3 one would have to write a bit at every home, with known errors, and define a one-bit answer of each home that is computed from a bounded part of its record. The specification contains no such bit. One would also need the theorems for the graph of the homes in place of the torus. The measurement would then be whether this answer settles at the right bit in every home, for every order of service. To use Theorem 5 the answer would also have to be computed from a memory of constant size. The five-bit source mask is no example. It only grows, so it changes at most five times at each register, and it reports which labels have arrived.

## What is open

1. How fast does the number of changes have to grow with $n$? Theorem 1 gives a rule with at most $3n-1$ changes per cell. By Theorem 5 every rule with the property (B) needs an unbounded number, and the lower bound from its proof grows extremely slowly.
2. What is the smallest number of states of a rule with the properties (A) and (B)? The rule here has six memory states, or seven states if the bit is part of the state.
3. What is the smallest number of states of such a rule under which a cell cannot tell its four neighbours apart? By Corollary 2 such rules exist.
4. Does a number of states that is linear in $q$ suffice in Theorem 4?
5. Which final readings occur at $d=q_c$ in Theorem 3?

## Check

Run `python3 -IBS check.py`. The [program](check.py) tests the example, the bound of Theorem 2, and Theorems 1 to 5, Proposition 1 and Corollary 2 on small tori. On a small supplied network it also tests the statement of RULE.md on the order of payments and the example with X, Y, Z and W. It also runs controls in which a condition is dropped or an error is added, and these must fail. The proofs do not depend on it.

The proofs were checked by independent readings with AI tools. Review by people is still to come.
