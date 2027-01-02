# Equality at one quarter on observer 19’s full records

All 156 cases left at a weak quarter bound in [the first cuts](CUTS.md) are decided. For the [fourteen receipt strings](RECORDS.md), with $D=D(w)$ and $D/2\le d<2D/3$,

$$
 P_d(w)\le P_d(0^{D-1}1)=1/4,\qquad
 P_d(w)=1/4\quad\Longleftrightarrow\quad d\ge D-19 .
$$

There are **150 strict comparisons** and **six ties**. The ties occur on the three strings with $i=20$, at dimensions 29–31 for $D=48$, 33–34 for $D=52$ and 37 for $D=56$. The comparison is for individual 100-bit records. The preparation and clock are those of observer 19 in the linked test. No independence between records is required.

## Distinct states at half probability

Here is a general fact about the autonomous classical predictor. A state has a fixed joint law of output and successor state, used anew at each request. Two labels (finite output strings) clash if they disagree before either ends.

**Lemma.** Suppose a word $u$ has probability at least $1/2$ from some start. For any pairwise clashing collection of its suffixes, one can choose **distinct** states giving each chosen suffix probability at least $1/2$.

For every suffix $u[j:]$, the best probability over states is at least half by conditioning on the first j outputs. If it is strictly above half, take a maximizing state. Such a state cannot realize another clashing label at half or more.

For the suffixes with maximum exactly half, fix **one** positive-probability trajectory emitting u. Use its state before output $j+1$. Indeed, the full probability is at most the probability of the prefix times the maximum for the suffix. Equality at half requires every state reached on that prefix with positive probability to attain the suffix maximum.

If two such choices at $j<k$ coincided, one could repeat the positive loop emitting $u[j:k]$ enough times to cover the longer suffix. At the common state the two clashing suffixes have total probability one. Therefore the periodic output must begin with at least one of them. Beginning with the longer gives the shorter, since the shorter is its tail displaced by a period. Beginning with the shorter gives the longer, by adjoining the period in front. Either is impossible. This proves the lemma.

In particular a probability of at least half requires at least $D(u)$ states, by the [suffix criterion](RECORDS.md#a-suffix-needs-room-in-a-state). The same proof applies to prefixes treated as words in their own right. For a list of labels, its **width** below is the number of distinct maximal elements under the prefix order. These maximal labels clash pairwise.

## Two cuts and the first two waits

Number the five ones from one at $(i,a,b,c,e)$, with $a=i+1$ and $b=i+19$. Offsets in slices start from zero, with the final endpoint excluded. For a fixed device let $M_j$ denote the maximum probability of $w[j:]$ over its states. These numbers are nondecreasing. At an owner (maximizing state) of j the prefix $w[j:r]$ has probability at least $M_j/M_r$.

Assume $M_0\ge1/4$ and
$$
 d\le d_* = \min\bigl(D-20,\lfloor(2D-1)/3\rfloor\bigr).
$$
Let v and t be the first offsets below D with $M_v\ge1/2$ and $M_t>1/2$, respectively, using D when absent. Thus $v\le t$.

We use the [first-stop argument](CUTS.md#conditioning-on-the-first-stop). For a wait $w[A:B]=0^{n-1}1$, set aside distinct states giving every suffix $w[h:]$, $A\le h<B$, probability strictly less than $M_A$. If k states remain, $k\le0$ is impossible. For $0<k<n$ this gives $M_A<M_B/2$, and for $2k<n$ it gives $M_A<M_B/4$ by the [strict excess bound](README.md). The latter applies to each last-departure path, since its excess exceeds k.

**First wait, $t\le b$.** For every $j\ge\max(a,t)$ below D, $w[j:]$ clashes with each $w[h:j]$ for $0\le h<i$. The latter contains the adjacent ones, while the later suffix has none. Nor can the later suffix be a prefix of that label. A repeated terminal substring starting below D would contradict the suffix criterion. The replay checks both directions including the shortest suffixes. At an owner of j the probability of $w[h:]$ is at most $(1-M_j)M_j<1/4$. These late owners are distinct. If $t\le i$, the remaining count satisfies $2k\le2(d_*-(D-a))<i$. If $i<t\le b$, then $k\le d_*-(D-b)<i$ and $M_i\le1/2$. Either case contradicts the first wait bound.

**Suppose $t>b$ and $v\le i$.** We have $M_i=M_a=M_{a+1}=1/2$. The prefix $w[:a]$ has probability at least half from a start attaining $M_0$. Thus the lemma supplies i distinct states for
$$
 E=\{w[j:a]:0\le j<i\},
$$
which all end in 11. Separately, apply the lemma to $w[a:]$ for the $D-a$ pairwise clashing suffixes at offsets $a,\ldots,D-1$.

An E state and a suffix state can coincide only if both labels have probability exactly half, since no 11 occurs after a. If they coincide and their first differing bit on the suffix occurs at use s of the original word, the rest of that suffix must be certain conditional on its distinguishing prefix. The two disjoint labels exhaust probability one. Hence $M_s=1$. For suffix starts $a\le j<b$ the clash comes by $b+1$, and for $a\le j<c$ it comes by $c+1$.

* If $M_{b+1}=1$, all $D-(b+1)$ owners from there on are disjoint from E. Add an owner of i. It emits $w[i:a+1]=10$ with certainty, excluding E, and gives the full suffix at i positive mass, excluding those certain later owners. This costs at least $i+1+D-(b+1)=D-19$ states.
* If $M_{b+1}<1=M_{c+1}$, the E states, the suffix states for $a\le j<b$ and the certain owners from $c+1$ on cost at least $i+(b-a)+D-(c+1)>d_*$ states.
* If $M_{c+1}<1$, the E states and the suffix states for $a\le j<c$ cost at least $i+(c-a)>d_*$ states.

In the second case the certain owners cannot serve an earlier suffix, by incompatibility.

**Suppose $v>i$.** At each owner of $j<v-1$ the label $w[j:v-1]$ has probability strictly above half. The lemma applied to $w[v:]$ supplies distinct states at half or more for all the later labels $w[j:]$, $v\le j<D$ (use the empty list for $v=D$). Thus
$$
 d\ge\operatorname{width}\big(\{w[j:v-1]:j<v-1\}\cup\{w[j:]:v\le j<D\}\big).
$$
The [integer check](half.py) verifies the preceding inequalities and enumerates this last list for each cut. The only surviving string has $(i,a,b,c,e)=(24,25,43,55,67)$ and $D=68$, with $d_*=45$. The possible v are 54, 55, 66, 67 and 68.

## Three equal intervals in the exceptional string

For $v\ge66$ take the last wait $[55,67)$. Early labels $w[j:55]$ incompatible with every tested suffix have width 43. Since $M_{55}<1/2$, their owners have label probabilities at least $1/(4M_{55})>1/2$. The tested suffixes there have probability at most $1-1/(4M_{55})<M_{55}$. This leaves at most two states for the twelve-use wait, a contradiction.

For $v\in\{54,55\}$ and $t\le56$, take the second wait $[25,43)$. The same early argument uses the 24 labels E, since $M_{25}<1/2$. Also set aside all twelve owners at offsets 56 through 67. For each such j the label $w[j:]$ clashes with every $w[h:j]$ for $25\le h<43$. The first-wait calculation applies to these owners and their labels clash with E. At most nine states remain for 18 uses and $M_{43}<1/2$, again impossible.

This leaves $M_{44}<1/2$ and $M_{55}=M_{56}=1/2$. Put $L=0^{11}1$ and, for $0\le r<12$, take
$$
 X_r=0^r1LL0^{33},\qquad Y_r=0^r1L0^{33},\qquad Z_r=0^r10^{33}.
$$
These are the full suffixes at $42-r,54-r,66-r$. Choose one maximizing state for each. The three maxima for any r are at least $1/4,1/4,1/2$ respectively.

1. The 24 labels E and six more labels $w[j:44]$ for $25\le j<31$ have probabilities strictly above half at their owners. At an $X_r$ owner the prefix $0^r10$ also has probability strictly above half, by division by $M_{44}$. All 42 labels clash pairwise, giving 42 distinct states.
2. Each $Y_r$ owner gives $0^r10$ probability at least half by division by $M_{56}$. Each $Z_r$ owner does too. Among the 42 states only the chosen $X_r$ owner can serve either. Each extra state can serve at most two r values because the twelve prefixes clash pairwise. With at most three extra states, at least six r must therefore use **one common owner for all three suffixes**.
3. At such an owner the three suffixes exhaust the probability, with weights $1/4,1/4,1/2$. They share their first 12 bits. After those 12 outputs every reached state is supported on the three disjoint continuation events
   $$
   Y_r,\qquad Z_r,\qquad 0^{22+r}.
   $$
   The mean probability of $Y_r$ is $1/4$, and its global maximum is $1/4$ by common ownership. Hence every reached state attains it. Select one giving $Z_r$ probability at least $1/4$ too, possible by averaging.
4. The selected state cannot support any of the first 30 labels at more than half, since those labels all clash with both $Y_r$ and $Z_r$. It cannot be any $X_s$ owner. For $s=r$, the event $X_r$ clashes with all three continuations, and for $s\ne r$ its first tick would be at a forbidden use. The selected states are distinct for different r for the same first-tick reason. This requires at least six extra states, contradicting the available three.

This excludes $M_0\ge1/4$ throughout the claimed strict range. Compactness of the finite row simplexes makes the bound strict for the optimum.

## Attaining the six ties

The [quarter upper bound](CUTS.md) already holds. When $i=20$, $D=e+1$, the two strings beginning at offsets 2 and 21 have the same 18 bits $0^{17}1$ and then differ. In a deterministic chain with one state per offset through $D-1$ and a quiet loop at the end, merge offsets 2 through 20 with 21 through 39 in order. The last merged state makes the two original choices with equal probabilities. The first visit must choose the earlier continuation and the second must choose the later one. This gives $1/4$ with $D-19$ states. Extra states can be unused.

Run `python3 -IBS half.py` in this folder. It reads the same fourteen full records, checks the widths, clash positions and bounds, and propagates the exact rational word probability through the three merged machines.
