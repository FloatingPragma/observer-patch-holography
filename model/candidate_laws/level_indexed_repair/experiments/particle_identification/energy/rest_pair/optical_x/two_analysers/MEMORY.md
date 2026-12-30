# How much must the flight remember?

**Fifteen orthogonal states suffice when the first analyzer can keep a bit. The exact minimum rises to 26 if the travelling system must preserve the information itself.** Both counts reproduce the same pairs of ternary answers in the [two-analyzer experiment](README.md) on level-indexed repair v0.1. The distinction concerns the detector's access to records. The final law remains open.

The [comparison with signed pages](PAGES.md) tests the missing source information on the same releases. Expanding the readout changes the exact bounds to 24 and 32.

## 2a · What the two observers read

Use all eight sources, six physical settings and the blank at each position. On each flight, the first reader and X each report positive, negative or unresolved from their single receipt. Keep the two mountings separate. For fixed source $s$ and first setting $p$, list X's seven answers in order of its own setting $q$. Call that list a signature. The first answer is independent of $q$ and agrees with the blank entry of the signature.

The [reader](dimension.py) matches the payments at both ends and constructs signatures from the local ternary answers. Both routes give the same 392 pairs of answers. Already **AB, CD, AC and AD** as second settings separate all fifteen signatures. No three nonblank settings do. Exhausting the subsets gives maxima 3, 8, 14 and 15 for one, two, three and four nonblank settings. Each setting is a separate exposure. X never reads fifteen different answers at once.

## 2b · What must reach X

Suppose the same source preparation enters whatever first operation is selected. The outgoing system carries all preparation-dependent information available at X. Its preparation is independent of the second choice. The receiver has no correlated side channel or entangled partner. Count dimension at the interface, allowing any quantum state and any measurement for each setting. These are ideal exact answers on the stated menu. A detector told the first setting or given an additional correlated record has a different interface.

Two distinct signatures require orthogonal supports. Some setting accepts one answer with certainty and gives that answer probability zero on the other. The corresponding effect is the identity on the first support and zero on the second. This gives the original fifteen-state bound.

Now require the first operation for each $p$ to preserve distinguishability on the carrier. A closed unitary suffices for that requirement. With the first analyzer blank, the eight sources give eight distinct signatures. Their inputs are therefore mutually distinguishable. At any one fixed $p$ they must remain so, even if several now give the same signature.

For each signature $r$ reserve $m_r$ orthogonal states, where
$$
m_r=\max_p \#\{s:\text{the answers after }(s,p)\text{ have signature }r\}.
$$
The distinct signature spaces are orthogonal even when their maxima occur at different first settings. The observations give

| Signature | Number of signatures | Largest number of sources at one first setting |
|---|---:|---:|
| One mark | 4 | 1 |
| Two marks | 6 | 2 |
| Three marks | 4 | 2 |
| Four marks | 1 | 2 |

Hence the dimension is at least $4+2(6+4+1)=26$. For example, with AB first, both A and B give the AB signature. With a blank first analyzer they differ. The first answer alone contains no record of that lost distinction.

**Both bounds are attained.** Give each source its blank signature and slot zero. At each first setting send it to the observed signature and rank it among the sources with that signature, starting at zero. This is an injection on the eight inputs. Complete it to a permutation of all 26 slots. Read the blank entry for the first answer and entry $q$ for the second. These diagonal readings preserve each prepared basis state. Alternatively keep only the signature on the carrier and deposit its index within that signature, zero or one, at the first device. The map into fifteen states times two remains injective and extends to a reversible device with a blank bit. Thus a single discarded bit is sufficient. Independent shared classical randomness cannot improve either zero-error bound, since the finite set of deterministic answers must hold jointly with probability one.

## What the cell symmetry permits

As a separate construction, use the [paper's charge convention](../../../../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L781). Suppose the entire carrier has exactly two weak units on $n$ addressable cells, with empty cells allowed, one local weak double available per cell, no colour and no further memory. Demand a singlet under a **common** weak rotation. A double on one cell gives one state. Two singles on distinct cells have one antisymmetric singlet. Different placements are orthogonal. Consequently
$$
d_n=n+\binom n2=\frac{n(n+1)}2.
$$
Every placement transforms by the same weak determinant and carries the same assigned charge $-1$. Uniform group operations alone cannot read the placement. With independent access to the placement space the fifteen-state table first fits on **five** cells, and the reversible table on **seven**, since $d_6=21$ and $d_7=28$. Mapping the 26 slots into any 26 such basis states and fixing the other two supplies the latter construction. Here five counts cell addresses. Each occupied cell has its own internal levels.

There is a placement rule for the fifteen signatures respecting all 24 permutations of the marks. Use cells A, B, C, D and a fifth cell F. Put a singleton twice at its named cell, a pair on its two named cells, a triple on F and the missing cell, and all four twice at F. The first device encodes the union of the source and first marks. The second reads the size of its union with the second setting. The code checks every answer on both routes. A classical record of the same union also suffices.

This is a capacity comparison on a supplied code. It establishes neither a physical coupling to those placements nor a particle made of two weak units. The signed outlet calibration at X does not identify a weak determinant. A test of the reversible alternative would need an extra comparison sensitive to the retained source within a repeated signature, for example undoing the AB operation on the carrier and then applying AC. Restoring the blank-source signatures would give positive for A and unresolved for B. A carrier retaining only the common AB signature must give the same distribution for both. The reversal must have no access to the first device's private record. The present terminal answers leave these implementations tied.

Run `python -IBS dimension.py` here to check the counts, the explicit permutations and the five-cell construction against the [paid books](books.json.gz).
