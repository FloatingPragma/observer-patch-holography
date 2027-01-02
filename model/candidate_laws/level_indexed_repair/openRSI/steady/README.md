# Can three clocks fail together when any two agree?

**2 January 2027 · Conditional theorem, standard mathematics.**

Three observers A, B and C record ten events. They agree on the order of all ten, and the order is ABBCCAABBC. They have no other common information. Take any two of the three lists alone. Then the events can be given times at which both observers recorded as evenly as one likes. For all three lists together this is impossible. Whatever times are chosen, one observer has an interval between successive records that is at least twice as long as another of its own intervals. So the answer to the question is yes.

The forced unevenness can grow with the length of the record. Let three observers agree on the order of $N\ge3$ events, and suppose that the record of any two of them alone can be timed as evenly as one likes. For each choice of times take the largest ratio of a longest to a shortest interval of the same observer. The infimum of this ratio over all choices of times is at most $\sqrt N+6N^{2/5}$ for every such order, and for some such orders it is at least $\sqrt N-N^{1/4}-1$. Below are bounds for $K$ observers when the record of any $q$ of them alone can be timed as evenly as one likes. The complete proofs are in [PROOFS.md](PROOFS.md).

**For the teams.** Agreement of calibrations pair by pair does not guarantee a joint calibration. A test whether all lists can be dated at constant periods on one common clock has to use at least three observers together. If the order of all $N$ events of three observers is known and every pair passes, Theorem 3 says how large the joint failure can be: about $\sqrt N$ for large $N$. Passing for all triples can also be too little. For large $N$ there are orders of $N$ events of four observers in which any three can be dated at constant periods, and all four together need a ratio of order $\sqrt N$.

**Tests on the reference law.** [Two observer books](PAYERS.md) give examples with exactly periodic pair fits and a positive joint obstruction. They also bound the delay variation needed to preserve regular dispatches. These are separate from the extremal theorems here.

## What the observers record and compare

**The record.** There are $K$ observers. Each of them records events, and the $K$ observers agree on the order of all $N$ events. This is a total order: for any two events of any two observers it is known which one came first. We write it as a word $w=w_1w_2\cdots w_N$ over an alphabet of $K$ letters, with one letter for each observer and one position for each event. No duration, no signal delay and no rate is known.

**Times.** A *timing* of $w$ assigns real numbers $t_1 < t_2 < \dots < t_N$ to the positions. An *interval* of a letter $X$ is a pair of positions $i < j$ that carry $X$ and have no $X$ between them. Its *length* is $t_j-t_i$. The *spread* of a letter is the ratio of the length of its longest interval to the length of its shortest interval. It is $1$ if the letter occurs at most twice. Two events can be arbitrarily close in time, and they keep their order.

**The spread of a word.** Let $S(w)$ be the infimum over all timings of the largest spread of a letter. The word is *steady* if $S(w)=1$. Then there are timings in which the intervals of each observer are as equal as one likes.

**Parts of the record.** The *projection* of $w$ onto a set of letters is the word obtained by deleting all other letters. A word is *q-wise steady* if its projection onto any $q$ letters is steady, and *pairwise steady* if this holds for $q=2$. A projection of a steady word is steady, so a q-wise steady word is pairwise steady for every $q\ge2$. Some letters are *exactly periodic together* if their projection has a timing in which all intervals of each letter have equal length. This is a stronger property than steadiness.

**The question.** For $2\le q < K$ let $S_{K,q}(N)$ be the largest value of $S(w)$ for q-wise steady words $w$ of length $N$ over an alphabet of $K$ letters. How does it grow with $N$?

**Two notions for Proposition 5.** Let $P$ and $P'$ be two arithmetic progressions of real numbers, infinite in both directions. A word over two letters $X$ and $Y$, infinite in both directions, *lists* them if it is obtained by writing $X$ for each point of $P$ and $Y$ for each point of $P'$ in increasing order. Two points that coincide may be written in either order. A word is *1-balanced* if for any two of its factors of equal length and any letter, the numbers of occurrences of this letter in the two factors differ by at most one. A factor is a block of successive letters.

## Worked example

The word $w$ is `ABBCCAABBC`, with positions 1 to 10.

**Each pair is steady.** The three projections are `ABBAABB`, `ACCAAC` and `BBCCBBC`. Up to renaming the letters and reversing the order, each of them is a factor of the first one. The first one is steady. For small $\varepsilon > 0$ put A at the times $0,1,2$ and B at the times $\varepsilon$, $1-\varepsilon$, $2+\varepsilon$, $3-\varepsilon$. The two intervals of A have length $1$. The intervals of B have the lengths $1-2\varepsilon$, $1+2\varepsilon$ and $1-2\varepsilon$.

**All three together are not.** Take any timing of $w$ in which all spreads are at most $r$. Let $a,b,c$ be the lengths of the shortest intervals of A, B and C.

| Interval | Contains the disjoint intervals | So |
|---|---|---|
| A from 1 to 6 | B from 2 to 3, C from 4 to 5 | $ra\ge b+c$ |
| B from 3 to 8 | C from 4 to 5, A from 6 to 7 | $rb\ge c+a$ |
| C from 5 to 10 | A from 6 to 7, B from 8 to 9 | $rc\ge a+b$ |

The sum of the three inequalities is $r(a+b+c)\ge2(a+b+c)$, so $r\ge2$. On the other hand, put the positions $2j-1$ and $2j$ at the time $j$ for $1\le j\le5$. Then all lengths are $1$ or $2$. Move the two positions of each pair apart by an arbitrarily small amount. This gives $S(w)=2$.

## Theorems

**Theorem 1.** Let $2\le q < K$ and $g=K-q$. As $N\to\infty$ with $K$ and $q$ fixed,

```math
S_{K,q}(N)\ \ge\ (1-o(1))\Big(\frac Ng\Big)^{g/(g+1)} .
```

**Theorem 2.** Let $2\le q < K$ and $N\ge2$. Then

```math
S_{K,q}(N)\ \le\ (2K-1)\,(2N)^{(K-2)/(K-1)} .
```

For $q=2$ the two exponents agree, and $S_{K,2}(N)$ is of order $N^{(K-2)/(K-1)}$ for each fixed $K\ge3$. For three letters the constant is known as well.

**Theorem 3.** For all $N\ge3$,

```math
\sqrt N-N^{1/4}-1\ \le\ S_{3,2}(N)\ \le\ \sqrt N+6N^{2/5} .
```

**Theorem 4.** For all $N\ge2$ we have $S_{4,3}(N)\le28\sqrt N$.

By Theorem 1 with $K=4$ and $q=3$ the order $\sqrt N$ in Theorem 4 is correct. Theorems 1 to 4 remain true if "q-wise steady" is replaced by the stronger condition that any $q$ letters are exactly periodic together. The upper bounds hold because the condition is stronger, and the words that prove the lower bounds satisfy it.

In the words behind Theorem 1 some observers begin late or end early. If each pair of records is a part of two complete periodic records in the sense of Proposition 5(a), the spread is bounded by a number that does not depend on $N$.

**Proposition 5.** Let $w$ be a word over an alphabet of $K\ge2$ letters.

* (a) If the projection of $w$ onto any two letters is a factor of an infinite word that lists two arithmetic progressions, then $S(w)\le18K$.
* (b) If the projection of $w$ onto any two letters is 1-balanced, then $S(w)\le72$.

The assumption of (b) implies that of (a). Part (a) covers pairs of periodic clocks that run through the whole record and can have simultaneous events, where the order written down for two simultaneous events is arbitrary. Under this weaker assumption the order $K$ of the bound cannot be improved: for every $K\ge3$ there is a word of length $4K-2$ that satisfies it and has $S(w)=K-1$.

## What one observer can predict for another

Take the reading of any one clock at each of the $N$ events, as long as the readings increase along the common order. These readings are a timing. So an observer who holds only the common order can compute $S(w)$ and tell the others: on your clock, and on every other such clock, at least one of the $K$ lists has a ratio of longest to shortest interval of at least $S(w)$. If $S(w) > 1$, no choice of origins and constant rates dates all $K$ lists at constant periods in the common order. This conclusion needs no comparison of clock readings. It depends on the total order of all events.

Pairwise steadiness is decided by counting. For two letters let $R_{XY}$ be the largest quotient $u/v$ such that some $u$ successive intervals of $X$ lie within $v$ successive intervals of $Y$, and zero if there are none. The pair is steady if and only if $R_{XY}R_{YX}\le1$. The two letters are exactly periodic together if and only if $R_{XY}R_{YX} < 1$. This is [Lemma 6](PROOFS.md#two-letters).

## How the proofs work

**Theorem 1** ([proof](PROOFS.md#words-with-large-spread)). For three observers take the order $AB^kAC^nBAC$. The first interval of A contains $k-1$ intervals of B, so $(k-1)b\le ra$. The last interval of B contains $n-1$ intervals of C, so $(n-1)c\le rb$. The last interval of A is covered by one interval of B and one interval of C, so $a\le r(b+c)$. Together

```math
r^2\Big(1+\frac r{n-1}\Big)\ge k-1 .
```

With $n$ of order $N^{3/4}$ and $N$ large this gives $r\ge\sqrt N-N^{1/4}-1$. If one letter is deleted, this chain of inequalities is broken, and the other two letters can be placed exactly periodically. For general $K$ and $q$ there is a chain of $g$ nested blocks in place of $B^k$ and a chain of $q-1$ nested blocks in place of $C^n$.

**The common tool for upper bounds** ([proof](PROOFS.md#timings-and-cycles)). Fix a unit of length $x_X$ for each observer and ask for times with all intervals of $X$ between $x_X$ and $rx_X$. Such times exist exactly if a weighted directed graph on the events has no cycle of negative weight. On a cycle each lower bound for an interval has to be paid by upper bounds for intervals that overlap it. An interval of $X$ either lies inside one paying interval of some $Y$, and the ratio $R_{XY}$ bounds how often this happens, or it is covered by several paying intervals. Lemma 9 turns this into two conditions on the units.

**Theorem 2** ([proof](PROOFS.md#proof-of-theorem-2)). For steady pairs the product of the ratios around any cycle of $\ell$ observers is at most $(2N)^{\ell-2}$ ([Lemma 14](PROOFS.md#ratios-around-a-cycle-of-letters)). The reason is that around a cycle some run of intervals is spanned by the records of a third observer, and the cycle can be shortened there. This bound yields units that satisfy the conditions of Lemma 9.

**Theorem 3** ([proof](PROOFS.md#proof-of-theorem-3)). To get the constant $1$ in front of $\sqrt N$, the units are chosen by hand, and each upper bound must pay the large amount $\sqrt N$ at most once on each cycle. This can fail if the first covering interval of one observer always pays. It can also fail if the last one always pays. Lemma 16 shows that the two rules cannot both fail on the same cycle.

**Theorem 4** ([proof](PROOFS.md#proof-of-theorem-4)). The conditions on the units are inequalities between maxima. If they have no solution, there is a certificate in the form of a directed graph on the four letters with one or several arcs from each letter. Steadiness of every triple leaves two possible graphs, and counting intervals excludes both.

**Proposition 5** ([proof](PROOFS.md#proof-of-proposition-5)). If every observer records through the whole word, the unit of an observer can be the inverse of its number of events. The numbers of events of the other observers in any interval are then known up to a fixed factor. This controls all payments.

## What was known before

[Lamport (1978)](https://doi.org/10.1145/359545.359563) studied the order of events in a system without a common clock. For two observers with exactly periodic records the possible orders are classical. Sturmian words are the infinite words over two letters that are 1-balanced and not eventually periodic ([Morse and Hedlund 1940](https://doi.org/10.2307/2371431)), and they are the cutting sequences of lines of irrational slope in the square grid ([Lothaire 2002, Chapter 2](https://doi.org/10.1017/CBO9781107326019)). For more letters the corresponding words are the billiard words in the cube and the hypercube ([Arnoux, Mauduit, Shiokawa and Tamura 1994](https://doi.org/10.24033/bsmf.2220), [Bédaride, Berthé and Julien 2026](https://doi.org/10.1016/j.tcs.2026.115754)).

[Durand, Guerziz and Koskas](https://arxiv.org/abs/0801.0558) studied infinite words over three letters whose two-letter projections are all Sturmian. They showed that such a word is 2-balanced and need not be a cubic billiard word. So it was known for infinite words that exactly periodic pairs do not imply an exactly periodic triple. [Vivion](https://arxiv.org/abs/2509.11172) studied words over any alphabet with 1-balanced two-letter projections. By Proposition 5(b) every finite factor of such words has a spread of at most $72$. [Provençal and Vuillon](https://doi.org/10.1016/j.dam.2014.03.010), [Paquin and Reutenauer](https://doi.org/10.1016/j.tcs.2010.10.007) and [Tarsissi, Menaa, Vuillon and Najman](https://doi.org/10.1016/j.dam.2026.06.028) combine or synchronize words of perfectly spaced letters.

The method of weighted directed graphs without negative cycles is used for interval orders with restricted lengths, see [Fishburn 1983](https://doi.org/10.1137/0604031), [Boyadzhiyska, Isaak and Trenk 2018](https://doi.org/10.2140/involve.2018.11.893) and [2019](https://doi.org/10.1016/j.dam.2019.06.021), [Biró, Kézdy and Lehel 2026](https://doi.org/10.1016/j.disopt.2026.100938) and [Kézdy and Lehel 2026](https://doi.org/10.1016/j.dam.2025.08.020). In scheduling the numbers of occurrences are given and a word with evenly distributed letters is sought ([Brauner and Crama 2004](https://doi.org/10.1016/S0166-218X(03)00222-1), [Corominas, Kubiak and Moreno Palli 2007](https://doi.org/10.1007/s10951-006-0002-8)). Here the word is given and the times are free. We did not find a bound for $S(w)$ or a similar quantity in the literature.

## What it says about level-indexed repair

No measurement on the law enters this note. The theorems apply to any total order of events that named observers agree on.

**A related example on the law.** The note [Three steady pairs with no joint steady clock assignment](../clock/returns/THREE_RATES.md) uses the receipt lists of the observers 19, 21 and 3 at opening 1486. On 124 measured preparations each pair of lists can be dated at constant positive periods in the strict order fixed by the shared payments, and the three lists cannot be dated so together. This shows on records of the law that regular pairs do not imply a regular triple. Its definitions differ from those here in two points.

* *Regular means exactly periodic there.* All intervals of a list must be equal, in the strict order. Steady here means that the intervals can be made as equal as one likes. The three lists are steady in this weaker sense: that note gives constant periods for all three in the non-strict order and concludes that the infimum of the largest ratio is exactly one. So it is no example with a spread bounded away from $1$.
* *The order is partial there.* It contains each observer's own order and the comparisons that payments establish. The theorems here need the order of all events. In a partial order each pair of observers may use a different completion to a total order, and our upper bounds are not proved for that case.

**The reading that would be needed.** To use the theorems on the law, take one named observer that registers a report of every event of the $K$ chosen observers in its own book. The order of these registrations is a total order, and $w$ is the word of the senders. The ratios $R_{XY}$ and the number $S(w)$ then follow by counting and by the exact method of [check.py](check.py). If every pair is steady and $S(w) > 1$, this observer can state that the reports of at least one of the $K$ senders arrived with a ratio of at least $S(w)$ between two of their intervals, on any clock at the place of registration. The statement concerns the arrivals. A conclusion on the times of sending needs a premise on the delays. The order in which a simulation serves unrelated events is no record of an observer and cannot be used as $w$.

## What is open

1. For $q\ge3$ and $K\ge5$ the exponent of $S_{K,q}(N)$ lies between $\frac{K-q}{K-q+1}$ and $\frac{K-2}{K-1}$. We do not know it in any of these cases. The smallest are $K=5$ with $q=3$, between $2/3$ and $3/4$, and $K=5$ with $q=4$, between $1/2$ and $3/4$.
2. Does $S_{K,2}(N)$ divided by $N^{(K-2)/(K-1)}$ have a limit for $K\ge4$? Theorem 1 bounds this quotient asymptotically from below by $(K-2)^{-(K-2)/(K-1)}$.
3. What is the order of the difference $S_{3,2}(N)-\sqrt N$? The largest spread of a word $AB^kAC^nBAC$ of length $N$ is $\sqrt N-N^{1/4}+O(1)$ ([Remark 12](PROOFS.md#words-with-large-spread)).
4. What is the best constant in Proposition 5(b)? A word with seven letters and 42 positions shows that it is at least $1.26$.
5. In a partial order of $N$ events let the events of each observer be totally ordered, and take the infimum of the largest spread over all times that respect the partial order. How large can it be if every pair of observers alone is steady? Every pairwise steady word is an example, so the lower bound of Theorem 1 with $q=2$ applies.

## Check

Run `python3 -IBS check.py`. The [program](check.py) computes rational bounds on $S(w)$ in exact arithmetic for the worked example, for all pairwise steady words over three letters with at most ten positions, and for seven words of Theorem 1, and it tests the periodicity of every $q$ letters. Two controls must fail: the spread $2-10^{-30}$ for the worked example, and the upper bound of Theorem 3 for a word whose pairs are not all steady. The [small values](PROOFS.md#small-values) come from this program. The proofs of the theorems do not depend on it.

The proofs were checked by independent readings with AI tools. Review by people is still to come.
