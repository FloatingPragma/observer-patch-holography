# Complete proofs for local error correction in every order

These are the proofs of the statements in [Can a local repair stop, forget the order of its updates and still remove errors?](README.md). The definitions of a memory rule, a schedule, the properties (A) and (B), the six-state rule and a persistent cell are given [there](README.md#what-the-observers-record-and-compare). Throughout, $N(x),E(x),S(x),W(x)$ are the northern, eastern, southern and western neighbours of the cell $x$ on the $n\times n$ torus with $n\ge3$.

Contents: [Proof of Theorem 1](#proof-of-theorem-1) · [Proof of Theorem 2](#proof-of-theorem-2) · [Proof of Theorem 3](#proof-of-theorem-3) · [Proof of Theorem 4](#proof-of-theorem-4) · [Rules that do not stop](#rules-that-do-not-stop) · [Proof of Theorem 5](#proof-of-theorem-5)

## Proof of Theorem 1

Let $L$ be the set of persistent cells. A dead cell never becomes live again. A cell *dies* in the step in which it changes from live to cancel.

**Lemma 1.** No persistent cell dies. Every other cell dies after finitely many steps.

*Proof.* Each $x\in L$ has a cell of $L$ with the same bit to its north or to its east, namely the next cell of its endless path. Consider the first step in which cells of $L$ die, and let $x$ be one of them. Before this step all cells of $L$ are live. So $N(x)$ or $E(x)$ is a live cell with the bit $v(x)$, and $x$ does not die, a contradiction.

Let $M$ be the set of cells that never die. There are at most $n^2$ deaths, so after some time no cell dies any more. Each $x\in M$ is updated again after this time and stays live. At this moment $N(x)$ or $E(x)$ is a live cell with the bit $v(x)$. This neighbour never dies, so it is in $M$. Hence one can walk from $x$ to the north or east through cells of $M$ with the bit $v(x)$ without end, and $x$ is persistent. $\square$

A cell is *holding* if its state is copy 0, copy 1 or cancel′. By the last line of the table of the rule, a cancelling cell does not change as long as its southern neighbour is holding. We then say that the southern neighbour *blocks* it.

**Lemma 2.** The following holds at all times in every run.

* (i) If $x$ is cancel′, then $N(x)$ is cancelling. If $x$ is copy $c$, then $N(x)$ is live with the bit $c$, or copy $c$, or cancelling. In particular, the northern neighbour of a holding cell is never idle.
* (ii) No column consists of holding cells only.

*Proof.* At the start all cells are live, and both statements hold. Suppose that they hold before a step.

(i) Let $x$ be cancel′ after the step. If $x$ was cancel′ before, then $N(x)$ was cancelling. If $x$ was a copy before, then $N(x)$ was cancelling too, since otherwise $x$ would not have changed to cancel′. In both cases $x$ was holding and blocked $N(x)$, so $N(x)$ is still cancelling.

Let $x$ be copy $c$ after the step. If $x$ was copy $c$ before, then $N(x)$ was live with the bit $c$, or copy $c$, or cancelling. A live cell stays live or becomes cancel, a copy stays or becomes cancel′, and a cancelling $N(x)$ was blocked by $x$. If $x$ was idle before, then $N(x)$ was live with the bit $c$ or copy $c$, and it stays so or becomes cancelling.

(ii) Suppose that after the step all cells of a column are holding. Before the step at least one cell $x$ of the column was not holding. The only way to become holding is from idle to a copy, so $x$ was idle. By (i) the cell $y=S(x)$ was not holding before the step, because its northern neighbour $x$ was idle. So $y$ has become holding in this step as well. This requires that $N(y)=x$ was live or a copy, a contradiction. $\square$

A *withdrawal* at $x$ is a maximal time interval in which $x$ is cancel′.

**Lemma 3.** Let $x$ be a cell, and let $m$ be the number of other cells in its column that die during the run. Then there are at most $m$ withdrawals at $x$, and $x$ changes its memory at most $3m+3$ times.

*Proof.* At a time during a withdrawal at $x$, go north from $x$. By Lemma 2(i) the northern neighbour of a cell in state cancel′ is cancelling. So one passes through cells in state cancel′ until the first cell $y$ in state cancel. Such a cell exists, since otherwise all cells of the column would be cancel′, against Lemma 2(ii). All cells to the north of $x$ up to and including $y$ are blocked by their southern neighbours, so none of them changes in the next step. Hence $y$ is the same cell during the whole withdrawal. We call it the *origin* of the withdrawal. It is different from $x$, it is in the column of $x$, and it has died.

Let $x_k$ be the cell that lies $k$ steps south of $y=x_0$. We show by induction on $k$ that $y$ is the origin of at most one withdrawal at $x_k$, for $1\le k\le n-1$. Since $y$ dies only once, it is in state cancel during a single time interval $I_0$. For $k\ge2$ let $I_{k-1}$ be the interval of the only withdrawal at $x_{k-1}$ with the origin $y$, if there is one. For all $k\ge1$ a withdrawal at $x_k$ with the origin $y$ lies within $I_{k-1}$. For $k=1$ this is clear. For $k\ge2$ the cell $x_{k-1}$ is in state cancel′ during such a withdrawal, and its origin is also $y$. In particular, there is no withdrawal at $x_k$ with the origin $y$ if there is none at $x_{k-1}$. Suppose that there are two of them. Between them $x_k$ becomes idle and then a copy. An idle cell becomes a copy only if its northern neighbour is live or a copy, but $x_{k-1}$ is cancelling throughout $I_{k-1}$. So there is at most one. This proves that there are at most $m$ withdrawals at $x$.

If $x$ does not die, it does not change. If it dies, its first two changes are from live to cancel and from cancel to idle. After that it runs through the cycle from idle to a copy to cancel′ and back to idle. Each completed cycle has three changes and contains one withdrawal. The last cycle may be incomplete. If it ends in cancel′, it contains a withdrawal and at most two changes. If it ends in a copy, it has one change. So there are at most $2+3m+1$ changes. $\square$

It follows that every run stops. Since every cell is updated again and again, no update changes anything at the end.

**Lemma 4.** At the end no cell is cancelling. All cells of a column without persistent cells are idle. In a column with a persistent cell every dead cell is a copy of the bit of the first persistent cell to its north.

*Proof.* Suppose that $x$ is cancelling at the end. It is not released, so $S(x)$ is holding. A copy with a cancelling northern neighbour would change, so $S(x)$ is cancel′. This argument applies to $S(x)$ in turn, and going south we find that all cells of the column are cancel′, including $x$ itself. This contradicts Lemma 2(ii).

So every dead cell is idle or a copy. The northern neighbour of an idle cell is idle, since the idle cell would change if it were live or a copy. The northern neighbour of a copy of $c$ is live with the bit $c$ or a copy of $c$, by Lemma 2(i).

Consider a column with persistent cells. By Lemma 1 these are exactly its live cells. Going north from a dead cell one reaches a persistent cell. An idle cell would have only idle cells to its north, so there is none. Hence all dead cells are copies, and the copied bit is passed on unchanged from the first persistent cell to the north.

Consider a column without persistent cells. All its cells are dead. If one of them were a copy, then all cells to its north would be copies, and the whole column would be holding, against Lemma 2(ii). So all its cells are idle. $\square$

Lemmas 1 and 4 give the final state in terms of the bit pattern alone, so it is the same for all schedules.

**The upper bound.** Let $x$ be a cell that dies, and let $m$ be as in Lemma 3. If the column of $x$ contains a persistent cell, then $m\le n-2$, and $x$ changes at most $3n-3$ times. If not, then $x$ is idle at the end, so its last cycle is complete. Then $x$ changes at most $2+3m\le3n-1$ times.

**The bound** $3n-1$ **is attained.** For $x=(i,j)$ let $\rho(x)\in\lbrace0,\dots,n-1\rbrace$ be the remainder of $i+j$ modulo $n$, and let $v(x)$ be the parity of $\rho(x)$. A step to the north or east raises $\rho$ by one modulo $n$. Two consecutive remainders have different parities, except for $n-1$ and $0$ when $n$ is odd. So a cell with $\rho(x)\ne n-1$ has no neighbour with the same bit to its north or east. Let $y_i=(i,0)$, and note that $\rho(y_i)=i$.

First update all cells with $\rho=0$ once. They die. One of them is $y_0$. Update $y_0$ twice more. It becomes idle, because $S(y_0)$ is live, and then a copy of $v(y_1)$.

Now let $i$ run from $1$ to $n-1$. At the beginning of round $i$ the cells $y_0,\dots,y_{i-1}$ are copies of $v(y_i)$, and $y_i,\dots,y_{n-1}$ are live.

1. Update $y_i$. It dies. For $i < n-1$ its northern and eastern neighbours have a different bit, and for $i=n-1$ they have $\rho=0$ and are dead.
2. Update $y_{i-1},\dots,y_0$ in this order. Each of them becomes cancel′.
3. Update $y_0,\dots,y_i$ in this order. Each of them becomes idle, because the cell to its south is not holding. For $y_0$ this cell is $y_{n-1}$, which is live if $i < n-1$ and in state cancel if $i=n-1$.
4. If $i < n-1$, update $y_i,\dots,y_0$ in this order. They become copies of $v(y_{i+1})$, and the next round can begin.

The cell $y_0$ changes twice when it dies and becomes idle. In each of the $n-1$ rounds it completes one cycle, whose first change is the copy made before the round. These are $2+3(n-1)=3n-1$ changes. Any continuation of this finite sequence is a schedule as claimed. This completes the proof of Theorem 1. $\square$

## Proof of Theorem 2

Call a cell *wrong* if $v(x)\ne b$ and *right* if $v(x)=b$. By Theorem 1 every cell reads $b$ at the end if the following two conditions hold.

* (C1) No wrong cell is persistent.
* (C2) Every column contains a right cell that is persistent.

The first $n$ cells of every path with steps to the north or east are distinct. To see this, consider $k$ consecutive steps of the path with $1\le k\le n-1$, of which $a$ go north and $k-a$ go east. These two numbers lie between $0$ and $n-1$ and are not both zero, so the path is not back at the cell where these steps began.

**Part (a).** Suppose that fewer than $n$ cells are wrong. Then some row contains no wrong cell. Going east along this row forever shows that all its cells are persistent. The row meets every column, so (C2) holds. A wrong persistent cell would be the start of an endless path of wrong cells, whose first $n$ cells are distinct. There are not that many wrong cells, so (C1) holds.

**Part (b), condition (C1).** If (C1) fails, there is a path of $n$ distinct wrong cells with steps to the north or east. There are $n^2$ starting cells and $2^{n-1}$ such paths from each of them. This is the *first bound*. The condition (C1) fails with probability at most

```math
n^2\,2^{n-1}p^n .
```

**Part (b), condition (C2).** Suppose that (C2) fails, so that no right cell of some column is persistent. Repeat the bits periodically on the infinite grid $\mathbb Z^2$, so that each cell of the torus corresponds to infinitely many points, and take $n$ consecutive points of this column. Let $K$ be the set of

* these $n$ points,
* all right cells that can be reached from a right one of them by steps to the north or east through right cells, and
* the northern and eastern neighbours of all these right cells.

A path of more than $n^2$ cells would visit a cell of the torus twice and could be continued without end, and its first cell would be persistent. So $K$ is finite. It is connected through the sides of the cells, and it has the following property. For every right cell in $K$ the cells to its north and to its east are also in $K$.

*The contour.* Regard the points of $\mathbb Z^2$ as closed unit squares. The squares outside $K$ fall into pieces, where two squares belong to the same piece if one can pass from one to the other through squares outside $K$ that share a side or a corner. Exactly one piece is unbounded. Let $D$ consist of all squares that are not in the unbounded piece, that is, of $K$ and its holes. The set $D$ is connected through sides, since going north from a square of a hole one reaches $K$. The unbounded piece is connected through sides and corners. So the boundary of $D$ is a single closed curve $\Gamma$ along grid lines that uses each edge at most once. At a point where two squares of $D$ meet only at a corner, the curve stays with the same square, as if a small corner of each square were cut off there. We call $\Gamma$ the *contour* and its number of edges $\ell$ its length.

The set $K$ meets at least $n$ rows, and in each of them the contour has at least two vertical edges, so $\ell\ge2n$. Each edge of $\Gamma$ faces the direction from the square inside to the square outside. In every row there are as many edges facing east as facing west, since along the row the set $D$ is entered and left alternately. In the same way as many edges face north as south. So $\ell/2$ edges face north or east.

Consider such an edge. The square inside belongs to $K$, because a square of a hole never shares a side with the unbounded piece. Its northern or eastern neighbour, across the edge, does not belong to $K$. By the property of $K$ the cell inside the edge is wrong. Each cell is counted at most twice in this way, once for each direction.

*Arcs of the contour.* The region $K$ can be larger than the torus, and then different points of $K$ can be the same cell of the torus. So we use only a part of the contour. Follow the contour with the inside on the left, and consider the $\ell$ arcs of $n$ consecutive edges. Every edge lies in $n$ of these arcs, so on average half of the edges of an arc face north or east. Hence there is an arc with at least $n/2$ such edges. There are at least $n/4$ different points inside of them, and all of them are wrong. From one edge to the next the point inside changes by at most one in each coordinate. So two different points inside the edges of an arc differ by at most $n-1$ in each coordinate and are different cells of the torus.

It remains to count arcs. Up to shifts by multiples of $n$ there are $4n^2$ possibilities for the first edge, namely $n^2$ for the square inside and four for the direction. The first edge and the directions of the other edges determine an arc and the points inside its edges, since the inside is on the left. Each of the other $n-1$ edges has at most three possible directions. For a given arc of the described kind the probability that all the required cells are wrong is at most $p^{n/4}$. This is the *second bound*. The condition (C2) fails with probability at most

```math
4n^2\,3^{n-1}p^{n/4}=\tfrac43\,n^2\,(81p)^{n/4}.
```

*The sum.* Since $p\le1$, we have $16p^4\le81p$ and $(2p)^n=(16p^4)^{n/4}\le(81p)^{n/4}$. So the first bound is at most $\frac12n^2(81p)^{n/4}$. The sum of the two bounds is at most $\frac{11}6n^2(81p)^{n/4}$, which is at most $2n^2(81p)^{n/4}$. This proves Theorem 2. $\square$

The count of contours and the constant $1/81$ are those of oriented site percolation in [Durrett](https://doi.org/10.1214/aop/1176993140). The arcs are needed because of the torus.

## Proof of Theorem 3

The cell $(i,j)$ has the row number $i$ and the *level* $t=i+j$. A step to the north or east raises the level by one. The row number grows by one in a step to the north and stays the same in a step to the east. In the coordinates $(i,t)$ oriented site percolation has the form that is used by [Hartarsky and Szabó](https://arxiv.org/abs/2103.15621), where the set of steps is called $X=\lbrace(0,1),(1,1)\rbrace$.

Two facts are needed. To state the second one, start on level 0 from all cells with $i\le0$, whether they are open or not, and follow all paths whose further cells are open. Let $R_t$ be the largest row number that is reached on level $t$.

* (P1) For $q < q_c$ there are constants $C,c > 0$ such that a given cell starts a path of $k$ open cells with probability at most $Ce^{-ck}$, for all $k$.
* (P2) For $q > q_c$ there is a number $\alpha > 1/2$ such that $R_t/t\to\alpha$ with probability one as $t\to\infty$.

Fact (P1) goes back to [Aizenman and Barsky](https://doi.org/10.1007/BF01212322) and, independently, to Menshikov. For oriented site percolation it is equation (20) in Section 4.2 of Hartarsky and Szabó. Fact (P2) is contained in their Theorems 1, 5.1 and 5.2. All these numbers are those of the arXiv version. The theorems state that the speed $\alpha$ of the largest row number is strictly greater than the speed of the smallest row number that is reached from all cells with $i\ge0$. If one exchanges the two coordinates $i$ and $j$, the row number $i$ on level $t$ becomes $t-i$. So the second speed is $1-\alpha$, and $\alpha > 1-\alpha$. For percolation on the edges of the grid the two facts are proved by [Durrett](https://doi.org/10.1214/aop/1176993140).

**First case.** Let $d < q_c$. The cells that can be reached from $(i,j)$ with at most $n-1$ steps are the cells $(i+a,j+a')$ with $a,a'\ge0$ and $a+a'\le n-1$. No two of them agree modulo $n$. So the probability that a given cell starts a path of $n$ cells with the bit 1 is the same on the torus as on the grid. By (P1) some cell of the torus starts such a path with probability at most $n^2Ce^{-cn}$, which tends to zero. If there is no such path, no cell with the bit 1 is persistent. Then by Theorem 1 no cell is live with the bit 1 or a copy of 1 at the end, and every cell reads 0.

**Second case.** Let $d > q_c$. Now $b=1$, and the right cells are the open ones. The wrong cells have the density $1-d < 1-q_c\le1/3$. By the first bound in the proof of Theorem 2 the probability that a wrong cell is persistent is at most $n^2(2-2d)^n$, which tends to zero. It remains to show that with probability tending to one every column contains a persistent right cell. For this purpose we build a closed path of right cells from eight pieces. The pieces lean alternately to the north and to the east, so consecutive ones cross.

Let $\alpha$ be the speed from (P2) for $q=d$, and put $\gamma=2\alpha-1 > 0$, $\varepsilon=\gamma/8$, $h=n/4$ and $t_k=\lfloor kh\rfloor$ for $k\ge0$. Define the numbers $x_k$ by $x_0=0$ and

```math
x_{k+1}-x_k=\begin{cases}(\alpha+\gamma/2)\,h&\text{for even }k,\\(1-\alpha-\gamma/2)\,h&\text{for odd }k.\end{cases}
```

So $x_{k+2}=x_k+h$ and $x_{k+8}=x_k+n$, while $t_{k+8}=t_k+2n$. Repeat the bits of the torus periodically on $\mathbb Z^2$. For even $k$ let $E_k$ be the event that there is a path from level $t_k$ to level $t_{k+2}$ whose cells after the first one are right and whose row numbers $i(t)$ satisfy

```math
x_k-\varepsilon h\le i(t_k)\le x_k,\qquad
\lvert i(t_{k+1})-x_k-\alpha h\rvert\le\varepsilon h,\qquad
\lvert i(t_{k+2})-x_k-2\alpha h\rvert\le\varepsilon h .
```

For odd $k$ the event $E_k$ is defined in the same way with $1-\alpha$ in place of $\alpha$ and $x_k\le i(t_k)\le x_k+\varepsilon h$ in place of the first condition.

*The events have probabilities that tend to one.* The event $E_k$ depends on fewer than $n$ consecutive levels and, since a row number grows by at most one per level, on fewer than $n$ consecutive rows, if $n$ is large. Different cells in this range are different cells of the torus. So the probability of $E_k$ is the same as for independent bits on $\mathbb Z^2$.

Let $k$ be even and $\delta=\varepsilon/8$. The differences $t_{k+1}-t_k$ and $t_{k+2}-t_{k+1}$ differ from $h$ by less than one, and rounding $x_k$ to an integer changes it by less than one. By (P2) the following holds with probability tending to one as $n\to\infty$.

1. The largest row number that is reached from the rows up to $x_k$ on level $t_k$ is at most $x_k+(\alpha+\delta)h$ on level $t_{k+1}$. On level $t_{k+2}$ it is at least $x_k+(2\alpha-\delta)h$ and at most $x_k+(2\alpha+\delta)h$.
2. From the rows up to $x_k-\varepsilon h$ on level $t_k$ one reaches at most the row number $x_k-\varepsilon h+(2\alpha+\delta)h$ on level $t_{k+2}$.
3. From the rows up to $x_k+(\alpha-\varepsilon)h$ on level $t_{k+1}$ one reaches at most $x_k+(\alpha-\varepsilon)h+(\alpha+\delta)h$ on level $t_{k+2}$.

Take a path that starts in the rows up to $x_k$ on level $t_k$ and ends at the largest possible row number on level $t_{k+2}$. If it started below $x_k-\varepsilon h$, or if it were below $x_k+(\alpha-\varepsilon)h$ on level $t_{k+1}$, its last row number would be at most $x_k+(2\alpha+\delta-\varepsilon)h$ by 2 and 3. This is less than $x_k+(2\alpha-\delta)h$, against 1. So the path has all the properties in $E_k$. For odd $k$ the same argument applies to the smallest row numbers, whose speed is $1-\alpha$.

*The pieces form a closed path.* The event $E_{k+8}$ is the same event on the torus as $E_k$. So with probability tending to one the eight events $E_0,\dots,E_7$, and hence all events $E_k$, occur. Let $\pi_k$ be a path as in $E_k$, and choose $\pi_{k+8}$ as the path $\pi_k$ moved by $n$ rows and $2n$ levels. We compare $\pi_k$ and $\pi_{k+1}$ for even $k$.

* On level $t_{k+1}$ the row number of $\pi_k$ is at most $x_k+(\alpha+\varepsilon)h$, and that of $\pi_{k+1}$ is at least $x_{k+1}=x_k+(\alpha+\gamma/2)h$, which is larger.
* On level $t_{k+2}$ the row number of $\pi_k$ is at least $x_k+(2\alpha-\varepsilon)h=x_k+(1+\gamma-\varepsilon)h$, and that of $\pi_{k+1}$ is at most $x_{k+1}+(1-\alpha+\varepsilon)h=x_k+(1+\gamma/2+\varepsilon)h$, which is smaller.

From level to level the difference of the two row numbers changes by at most one. So it is zero on some level between $t_{k+1}$ and $t_{k+2}$, and the two paths share a cell $z_k$ there. This level lies above the first levels of both paths, so $z_k$ is a right cell. For odd $k$ the same holds with the roles of larger and smaller exchanged.

The cells $z_k$ and $z_{k+1}$ both lie on $\pi_{k+1}$, and $z_{k+1}$ has the higher level. Go from $z_k$ to $z_{k+1}$ along $\pi_{k+1}$, for $k=0,1,2,\dots$ in turn. This is an endless path through right cells with steps to the north or east. It closes on the torus if one chooses $z_{k+8}$ as the moved copy of $z_k$. So all its cells are persistent. On level $t_k$, which is close to $kh$, its row number differs from $kh/2$ by a bounded multiple of $h$. So its column number $j=t-i$ grows without bound. It grows by at most one per step, so the path visits every column. Hence every column contains a persistent right cell, and by the conditions (C1) and (C2) every cell reads 1 at the end. This completes the proof of Theorem 3. $\square$

## Proof of Theorem 4

Let $X_t(x)$ be the memory of $x$ after $t$ steps of the synchronous run of $F$, let $T$ be the first time with $X_{T+1}=X_T$, and put $X_{-1}=X_0$.

**The new rule.** The memory of a cell is a triple $(c,a,a')$. It consists of a clock $c$ modulo three, the *present state* $a$ and the *previous state* $a'$ of the cell in the run of $F$. At the start the clock is 0, and both states are the starting value of $F$. The reading is that of $F$ for the present state. An update of a cell $x$ with the memory $(c,a,a')$ consists of the following steps.

1. If one of the four neighbours has the clock $c-1$ modulo three, nothing changes.
2. Otherwise take the present state of each neighbour with the clock $c$ and the previous state of each neighbour with the clock $c+1$. Let $a^\ast$ be the new state that $F$ assigns to $x$ from these states, the state $a$ of $x$ and the bits.
3. If $a^\ast=a$ and no neighbour has the clock $c+1$, nothing changes. Otherwise the new memory is $(c+1,a^\ast,a)$.

Without the first sentence of item 3 this is the known scheme described by [Gács](https://arxiv.org/abs/cs/0101026) and [Nehaniv](https://doi.org/10.1142/S0218196704002043). This sentence lets a cell advance its clock only if its own state changes or a neighbour is already ahead. The same condition is used by [Devismes and others](https://arxiv.org/abs/2307.06635), where every cell stores its whole history.

**Claim (the history).** In every schedule each cell $x$ goes exactly through the following memories in this order.

```math
\bigl(t\bmod3,\;X_t(x),\;X_{t-1}(x)\bigr),\qquad t=0,1,\dots,T.
```

*The cells follow the synchronous run.* Let $\tau(x)$ be the number of changes of $x$ so far. We show first that at all times $\lvert\tau(x)-\tau(y)\rvert\le1$ for neighbours $x$ and $y$, and that the memory of $x$ is the one in the claim for $t=\tau(x)$. This holds at the start. Suppose that it holds before a step in which $x$ changes, and let $\tau(x)=t$. Each neighbour $y$ has $\tau(y)\in\lbrace t-1,t,t+1\rbrace$, and the clocks modulo three distinguish these values. The value $t-1$ does not occur, because $x$ changes. So the states that $x$ uses are $X_t(y)$ for all neighbours $y$, and the new state is $X_{t+1}(x)$. After the step $\tau(x)=t+1$. A neighbour with $\tau(y)=t$ has now $t$ or $t+1$. A neighbour with $\tau(y)=t+1$ has not changed in this step, because $x$ was behind it. So the differences are still at most one.

*No cell passes* $T$. Consider the first step in which some cell $x$ with $\tau(x)=T$ changes. Before this step no cell has $\tau=T+1$. No neighbour of $x$ has $\tau=T-1$, because $x$ changes. So all neighbours of $x$ have $\tau=T$, and $a^\ast=X_{T+1}(x)=X_T(x)=a$. By item 3 the cell $x$ does not change, a contradiction.

*All cells reach* $T$. There are at most $Tn^2$ changes, so every run stops, and at the end no update changes anything. Let $t$ be the smallest value of $\tau$ at the end, and suppose that $t < T$. If $\tau=t$ for all cells, then $X_{t+1}\ne X_t$ shows that some cell $x$ has $X_{t+1}(x)\ne X_t(x)$, and an update would change this cell. If $\tau$ is not constant, some cell with $\tau=t$ has a neighbour with $\tau=t+1$, because the torus is connected. It has no neighbour with $\tau=t-1$, so an update would change it. Both contradict the end of the run. Hence $\tau=T$ for all cells, and the claim is proved.

The present state at the end is $X_T(x)$, so the final readings are those of the synchronous run of $F$. There are $3q^2$ triples. For the six-state rule the previous and the present state are equal, which gives six pairs, or they are one of the seven possible changes: live to cancel, cancel to idle, idle to copy 0, idle to copy 1, copy 0 to cancel′, copy 1 to cancel′, cancel′ to idle. So there are at most $3\cdot13=39$ memories. This proves Theorem 4. $\square$

**The number of changes.** Each cell changes exactly $T$ times. For the six-state rule this number can be of order $n^2$. To see this, put ones at the cells $(2k,j)$ with $j\ne-2k-1$ for $0\le k < \lfloor n/2\rfloor$ and at the cells $(2k+1,-2k-2)$ for $0\le k < \lfloor n/2\rfloor-1$, with all numbers modulo $n$, and zeros elsewhere. The ones form a single path of $n\lfloor n/2\rfloor-1$ cells with steps to the north or east. No cell of the path has a neighbour to the north or east with the bit 1 besides the next one. In the synchronous run the cells of the path die one after the other from its end, so $T\ge n\lfloor n/2\rfloor-1$.

## Rules that do not stop

**Proof of Proposition 1.** Let $X_t$ be the pattern of memories after $t$ steps of the synchronous run of $F$. Every cell runs a slow and a fast copy of $F$. In odd steps only the fast copy makes a step of $F$, and in even steps both copies do. So after $2t+1$ synchronous steps the slow copies form the pattern $X_t$ and the fast copies form the pattern $X_{2t+1}$. On a finite torus the synchronous run of $F$ becomes periodic, and $X_{2t+1}=X_t$ holds if $t$ is large and $t+1$ is a multiple of the period. Let $t_0$ be the smallest $t\ge0$ with $X_{2t+1}=X_t$, and put $T=2t_0+1$.

*The rule.* In the construction for Theorem 4 let $a$ and $a'$ now be the present and the previous pair of states of the two copies. The clock $c$ counts modulo six, so its parity tells which copies make the next step. For even $c$ the next step is odd, and only the fast copy moves. The reading is that of $F$ for the slow copy. Items 1 and 2 stay the same, with the clocks compared modulo six. Item 3 is replaced by the following one.

* If $c$ is odd, the two states in $a$ are equal and no neighbour has the clock $c+1$, nothing changes. Otherwise the new memory is $(c+1,a^\ast,a)$.

*The history.* We claim that in every schedule each cell goes exactly through the memories that it has after the steps $0,1,\dots,T$ of the synchronous run of the two copies, with the clock modulo six and the pair of the step before. The proof for Theorem 4 applies, and it uses item 3 at two places.

* First, suppose that $\tau=T$ holds for a cell and its four neighbours. Then the clock of the cell is odd, its two copies are equal and no neighbour is ahead. So an update does not change it. Hence no cell passes $T$.
* Second, suppose that $\tau=s < T$ for all cells. Then $s$ is even, or $s=2t+1$ with $t < t_0$ and the two copies differ in some cell. In both cases an update would change some cell. If $\tau$ is not constant at the end and its smallest value is below $T$, some cell with the smallest value has a neighbour that is ahead and none that is behind, and an update would change it. Hence all cells reach $T$.

*The final readings.* At the end the slow copies form the pattern $X_{t_0}=X_{2t_0+1}$. In the synchronous run of $F$ this pattern comes back after every $t_0+1$ steps, so its readings are those at which the cells settle. The clock has six values and there are $q^2$ pairs, which gives at most $6q^4$ memories. $\square$

Two copies with different speeds are a known way to find cycles (Knuth, The Art of Computer Programming, volume 2, Section 3.1, Exercise 6).

**Proof of Corollary 2.** Proposition 6.3 of [Czerner, Guttenberg, Helfrich and Esparza](https://arxiv.org/abs/2102.11630) (arXiv version) gives an automaton for all networks with at most four neighbours per cell in which an update depends only on the state of the cell and on how many of its neighbours have each state. If the cells are updated one at a time, all of them report 1 from some time on if at least half of the input bits are 1, and 0 otherwise. We use its construction with one change, which is described below and does not affect this statement. By Theorem 11 of [Esparza and Reiter](https://arxiv.org/abs/2007.03291) there is an equivalent automaton of the same kind for all schedules, synchronous ones included. That theorem is stated for automata that work on all networks. Its proof compares a network only with a cover in which the cells have as many neighbours as before, so it holds here too. The input bit gives the starting state there, and one more state turns this into a memory rule. Apply Proposition 1, whose construction treats the four neighbours alike. $\square$

**The change in the construction.** We use the construction of Section 6.1 (arXiv version) with one change: a cell that is in phase 2 of the absence detection when a broadcast arrives continues with the state it has already computed in this round, and not with its state before the round. Then both sides of every exchange are kept, and the broadcast acts on the numbers that the leaders have seen, as the proof of Lemma D.4 there uses. Without the change one side of an exchange can be kept and the other undone, and then the sum of the numbers is not preserved.

*The terms.* Every cell stores a number, and the numbers start with $1$ and $-1$. Some cells are *leaders*. The absence detection runs in *rounds*, and in each round a cell passes through the phases 1, 2 and 0. When a cell enters phase 1, it computes its new number by an *exchange* of units with its neighbours, which preserves the sum of all numbers. It also takes a distance label. A leader takes the root label, and every other cell takes a label that follows the label of a neighbour in phase 1. A cell stays in phase 1 as long as a neighbour is in phase 0, or a neighbour in phase 1 has the label that follows its own. At the end of a round each leader has seen the new states of a part of the cells, and together these parts contain all cells. A leader that has seen only numbers from $-4$ to $4$, or only negative ones, waits in phase 0 and starts a *broadcast*, which doubles all numbers or rejects the input.

*The notation.* Three places are read as the proofs there need them. The states that a leader has seen include its own. Doubling acts on all numbers from $-4$ to $4$. The neighbourhood called old(N) there also counts the neighbours in phase 1 that have the root label.

*The proof carries over.* By Lemma 4.7 there one may look at a run in which each broadcast is a single step. A leader that receives a broadcast without starting it enters an error state, and the computation restarts later with fewer leaders, as in the proof there. So consider a broadcast that is started by all leaders. Each of them has finished a round and waits in phase 0. Let $r$ be the smallest number of rounds that a leader has finished since the last broadcast. We count for each cell how often it has changed its phase since then. By Lemma B.5 there these phase counts differ by at most one for neighbours.

1. No cell has begun round $r+1$. Otherwise there are neighbours $y$ and $z$ such that $y$ is in phase 1 of round $r+1$ and $z$ has not entered this round. Then $y$ cannot leave phase 1. If $y$ is no leader, its label follows the label of a neighbour that is in phase 1 of the same round, and this neighbour cannot leave phase 1 before $y$. Since the labels form no cycle by Lemma B.15 there, going on in this way leads to a leader in phase 1. This leader does not start the broadcast, a contradiction. So all leaders have finished exactly $r$ rounds.
2. Every cell has finished phase 1 of round $r$. Otherwise some cell has a phase count of at most $3r-2$, while the leaders have the phase count $3r$. The phase counts of neighbours differ by at most one, so on a path between these cells some cell has the phase count $3r-2$. It is in phase 1 of round $r$. As in step 1 its labels lead to a leader that is still in this phase, a contradiction.
3. So every cell is in phase 2 or phase 0 of round $r$ and has made the exchange of this round. Its new number is the number after this synchronous step, and the leaders together have seen the new states of all cells.

With the change the broadcast acts on exactly these new numbers. The rest of the proof of Lemma D.4 there stays the same. $\square$

The rule has the property (B) with $p_0=1/2$. If each bit differs from $b$ independently with probability $p < 1/2$, then by the law of large numbers more than half of the bits are equal to $b$ with probability tending to one.

## Proof of Theorem 5

Let a memory rule of radius $r$ with the property (B) be given. We show by induction on $k$ that there are a size $n > 2r$, a bit pattern $u$ on the $n\times n$ torus, a finite sequence of single updates $x_1,\dots,x_M$ and a cell $z$ that changes its reading at least $k$ times during these updates. For $k=0$ there is nothing to show. Let them be given for some $k$, and let $c$ be the reading of $z$ after the $M$ updates. The idea is to let the same run happen in the middle of a much larger torus whose bits are mostly $1-c$.

**Copying a run into a block.** Let $B$ be a square block of $m\times m$ cells in a larger torus, with $m$ a multiple of $n$. Fill it periodically with copies of $u$. Each cell of the block then corresponds to a cell of the small torus. The *depth* of a cell of $B$ is the smallest number of steps that lead from this cell to a cell on the border of $B$. In stage $i$ update all cells of $B$ that correspond to $x_i$ and have depth at least $ir$, one after the other. We claim that after stage $i$ every cell of depth at least $ir$ has the same memory as the corresponding cell of the small torus after the updates $x_1,\dots,x_i$.

This holds for $i=0$. Suppose that it holds for $i-1$, and let $y$ be a cell of depth at least $ir$. If $y$ does not correspond to $x_i$, neither $y$ nor its counterpart changes at this stage. If it does, then all cells that the update of $y$ depends on lie in $B$ and have depth at least $(i-1)r$. Two different cells of $B$ that correspond to $x_i$ have a horizontal or vertical distance of at least $n > 2r$ within $B$. Around the torus their distance is larger than $2r$ as well, because both have depth at least $r$. So the updates of this stage do not influence each other. Hence the update of $y$ uses the same bits and memories as the update of $x_i$ in the small torus. Here $n > 2r$ also ensures that the cells within the radius $r$ are different cells of the small torus. This proves the claim.

Choose $m$ so large that some cell $z'$ of $B$ that corresponds to $z$ has depth at least $Mr$. During the $M$ stages $z'$ has the same sequence of memories as $z$. So it changes its reading at least $k$ times and reads $c$ after the last stage.

**Finding the block in a correctable pattern.** Let $b=1-c$, and choose $p > 0$ with $p < p_0$ and $p < 1/2$. On an $n'\times n'$ torus let the bits differ from $b$ independently with probability $p$. The torus contains $\lfloor n'/m\rfloor^2$ disjoint blocks of size $m\times m$. Each of them carries the pattern described above with probability at least $p^{m^2} > 0$. So the probability that at least one of them carries it tends to one as $n'\to\infty$. By (B) the probability that under every schedule all cells read $b$ from some time on tends to one too. For all large $n'$ the sum of the two probabilities exceeds one, and there is a bit pattern for which both events happen.

Take this pattern. Carry out the $M$ stages in the block, and continue with any schedule of single updates. The cell $z'$ has changed its reading at least $k$ times in the block and reads $c$ after the last stage. By the choice of the pattern it reads $b\ne c$ from some time on, so it changes its reading at least once more, after finitely many single updates. This proves the statement for $k+1$. The argument yields such a pattern for every large $n'$, which is the claim of Theorem 5. $\square$

**Proof of Corollary 1.** A reading depends only on the fixed bit and the memory of the cell, so it cannot change more often than the memory. By Theorem 5 the number of changes of the memory has no bound that is the same for all $n$. If the memories move only forward along a finite order, a cell changes at most as often as there are states less one. $\square$
