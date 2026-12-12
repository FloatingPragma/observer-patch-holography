# What if the weak detector chooses a different basis?

**At most two distinct diagonal readings can carry pure weak doublets on five or seven sites.** This applies to a common signed word comparison with the same weak lowering test on all lines. The two examples are five positions with two upper letters and seven positions with three. Each comparison includes the appropriate electric writes. A free delay on true bridges with common exterior evolution, or an exchange sequence that returns every word and leaves only a phase, has this form. An instrument mixing the words, or one resolving additional observer records, needs a separate analysis.

[Exact certificate](support.json) · [Reproduce](support.py) · [Five-position counting proof](Echo.lean) · [Two measured bridge comparisons](README.md)

## From observer readings to disjoint supports

For $2k+1$ weak positions, use the charged arm where a word $W$ names the $k$ uppers. The rows of $L$ label the sets of $k-1$ uppers left by lowering one. A column is 1 in precisely the rows contained in its word. The pure-doublet comparison requires $Lv=0$. A line is a nonzero vector of amplitudes recovered up to one common factor by the comparison. Write $D$ for the diagonal matrix of measured work values or delay factors in the original word order. Two lines with different factors must use disjoint sets of words. Any shared word would give the same factor to both.

This also bounds a repeatable signal that starts as a superposition. If $D$ has $s$ distinct factors $z_j$, decompose the signal into the corresponding groups $v_j$. For exact weak retention at the initial comparison and each of the next $s-1$ repeats one must have
\[
 \sum_j z_j^r L v_j=0,\qquad 0\le r<s .
\]
The determinant of this Vandermonde matrix is the product of all pair differences and hence nonzero. Every $v_j$ therefore passes the same weak test separately. Distinct energies aliased by one sampled delay are indistinguishable in that delay. The claim concerns distinct readings on the stated comparison.

For five sites, group the ten words by their intersection with any one nonzero upper pair of amplitude $z$. The sums for both letters, only the first, only the second and neither are $z,-z,-z,z$ from the two local lowering rows and their total over all sites. Each line therefore occupies at least four words. Three disjoint sets would need at least twelve. All 120 three-column submatrices have rank three. A supplied diagonal with one value on 01,12,23,03 and a second value on the complement attains two lines.

## Which seven-position line can be that small?

There are 35 upper triples. Three disjoint supports would force at least one support of size $m\le11$. Let a letter be active if it occurs in any nonzero triple. Label its degree by the number of those triples containing it. Every pair sum vanishes by $Lv=0$. Summing gives zero for each letter and for all triples. By inclusion and exclusion, the sum on triples disjoint from a chosen triple is the negative of its coefficient. Thus there must be at least six active letters.

At any active letter, remove it from the triples containing it. The resulting pairs form the edges of a graph on six possible other letters. Each vertex has zero incident coefficient sum, by the original pair equations. In particular an incident vertex must have at least two edges. The [link survey](support.py) checks all 4,943 choices of one through five edges by this condition and exact null spaces. Exactly 45 choices admit all coefficients nonzero. Each is a four-cycle. The degree of any active letter in the original triples is therefore either four or at least six.

**Six active letters.** Each triple has a unique complementary triple of opposite amplitude. Each active letter occurs in exactly half the support. With $m\le11$ that requires four occurrences and $m=8$. The four-cycle at a letter uses four of the five others. Each active letter therefore has a unique missing partner. This partitions the six letters into three pairs. The only eight possible triples choose one letter from each pair, and every one must occur.

**Seven active letters.** Degrees sum to $3m\le33$, so no degree exceeds nine. The only lists are six fours with a six at $m=10$, six fours with a nine at $m=11$, or five fours with a six and a seven at $m=11$. Every used pair touching a degree-four letter has multiplicity two by the four-cycle condition. At most one pair can therefore have odd multiplicity. At each letter the incident pair multiplicities sum to twice its degree, so a single odd pair is impossible. The total of all pair multiplicities is $3m$, excluding $m=11$.

For $m=10$ let $h$ be the degree-six letter. Every used pair has multiplicity two. Hence $h$ has six neighbours and each neighbour has four neighbours counting $h$. The six triples through $h$ mark six edges amongst the neighbours, two at each one. Each neighbour has only one other edge once the contact with $h$ and those two edges are accounted for. The other edges thus form a matching. Each of the four triples avoiding $h$ needs at least two marked edges, since no triangle contains two edges of a matching. This requires eight uses of marked edges. Only six are available, because each marked edge already occurred once with $h$ and can occur just twice in all. This excludes the final seven-active-letter case.

## Can two more lines fit beside the eight words?

Rename the three pairs 01, 23, 45 and the unused letter 6. Their eight choices leave 27 words. The matrix $L$ restricted to those 27 columns has a six-dimensional kernel. Let $V$ be its printed 27 by 6 basis. Form the 21 columns $V_{\cdot i} V_{\cdot j}$ by multiplying entries in corresponding rows for $i\le j$. The [receipt](support.json) specifies a 21-row minor with determinant **2** over the integers.

If two other lines $Va,Vb$ had disjoint support, their entrywise product would vanish. The minor forces every coefficient of that product to be zero. These coefficients are $a_i b_i$ and $a_i b_j+a_j b_i$. Choose any $a_i\ne0$. Then $b_i=0$, and every other $b_j$ also vanishes. This contradicts a second nonzero line on the complement. The calculation gives two explicit lines for a supplied diagonal as a sensitivity check.

The result excludes three distinct stationary doublet readings in this class even if observers choose their basis after the experiment. The bound uses no fit, clock scale, field value or graph outside the weak comparison. It does not address additional degrees of freedom, a different comparison at the two ends, or an unobserved intermediate lifetime. The actual one-record responses on the path, stars and relay have a [separate test](../release_energy/README.md).

Run from this directory with Python and SymPy.

~~~sh
python3 -B support.py --verify
~~~
