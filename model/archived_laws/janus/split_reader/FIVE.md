# Why five comparisons cannot identify a direction

**2a · Bound on the proposed [joint measurement](REFLECTION.md).** A receiver cannot recover all twelve directions without error from five pages under the assumptions below. A shorter fixed list would give a five-page procedure by appending independent comparisons and ignoring them. This is a lower bound for a proposed instrument. Janus v1 changes the retained direction after each comparison. The final law remains open.

## What the receiver sees

Hold one unknown signed direction fixed. Condition on a public list $Q$ of five requests independent of it. Give the receiver only $Q$ and the [two signs on each page](../MEASUREMENTS.md#the-full-page). Take one representative per axis and undo the known request signs. Write $H$ for the six-by-six sign table in the [cancellation calculation](CANCELLATION.md).

The hidden list $K$ of pole axes may have any joint law independent of the input given $Q$. At each slot, conditional on **all** of $Q$, the requested axis has probability $\sqrt5 b$ and each other axis has probability $b=1/(5+\sqrt5)$. Conditional on the lists and input, the pole orientations are independent fair signs. Thus the second signs are independent fair signs even given the verdicts. The receiver gains exactly the information in the verdict word.

For input representative $i$, request $q$ and pole axis $k$, the verdict is $H_{ik}H_{kq}$. Reversing the input negates the word. Count a word and its negative as one class. Exact recovery requires disjoint sets of classes for distinct input axes. There are only $2^5/2=16$ classes.

## Which axes must appear?

Switching representatives multiplies rows and matching columns of $H$ by signs. It preserves collisions and lets us make any chosen row positive. On the other five axes the negative edges then form a pentagon. Indeed $H^2=2H+4I$ gives two negative neighbours per vertex there.

Every possible $K$ must contain at least five axes. If it misses $u,v$, make row $u$ positive and order the pentagon as $v,1,2,3,4$. Rows 2 and 3 are opposite on all four numbered columns. They therefore give the same class. Thus no pole axis can occur twice. Nor can a request axis occur twice, since its expected pole count would be at least $(2\sqrt5+3)b>1$.

## The collision

Call a verdict at $q$ an error for $i$ if it differs from $H_{iq}$. At $q=i$ there is no error. Otherwise its probability is $2b$. For distinct $i,j,q$, make row $q$ positive. The two error sets of pole axes are the pentagon neighbours of $i$ and of $j$. Adjacent vertices have no common neighbour and nonadjacent ones have one. Hence, on the same hidden list,

$$
\Pr(E_i(q)\cap E_j(q))=
\begin{cases}
0 & H_{ij}H_{jq}H_{qi}=-1,\\
b & H_{ij}H_{jq}H_{qi}=+1 .
\end{cases}
$$

Here $E_i(q)$ denotes the error event. The coupling uses input independence of $K$. It does not require the receiver to observe two inputs.

Some axis $i$ has a **single common error event** across all its oblique slots. Otherwise each of the five requested axes would need at least three classes and the omitted axis at least two, exceeding sixteen. Indeed a requested axis has its word orientation fixed by its own slot. With at most two words all its oblique errors of equal probability $2b<1/2$ must occur on the same word. For an omitted axis with just one class the two possible words are opposites, so the same argument applies.

Make row $i$ positive. Take any other requested axis $j$. Among requests outside $i,j$ both signs of $H_{jq}$ occur, since the pentagon gives two of each and at most one axis is omitted. By the intersection formula, errors for these two groups cannot be the same event.

Suppose $j$ has at most three classes. Its own slot fixes orientation. One word has probability at least $1/3>2b$, hence never errs. Two distinct events of probability $2b$ on the remaining two words must each consist of one word. The intersection formula assigns one to all negative slots outside $i,j$ and the other to all positive ones there.

On the word that errs at the negative slots, every verdict outside $i,j$ is positive. Slot $j$ is positive too. This collides with $i$. Its common error and no-error words, up to negation, cover both choices at slot $i$ if present, and the all-positive class if absent.

Thus every other requested axis needs at least four classes. There are at least four such axes. They exhaust all sixteen classes before counting $i$, a contradiction.
