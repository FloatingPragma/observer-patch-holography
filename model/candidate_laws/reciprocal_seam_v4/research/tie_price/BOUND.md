# A lower bound for every separated channel

Use the [local sign prices](README.md) on the alternating infinite path with exactly n ≥ 1 occupied sites. The tags keep their order. Coordinates below label the successive ports along the path. One cell has two sites. The price comparison is made just before an even visit. Let A be the product of the even half visits T = (I+iS)/(1+i). R translates **to the right** by one site, so (Rψ)(Y) = ψ(Y−1) on ordered address sets. L is its inverse.

For a right move we will prove

    ‖(A−R)ψ‖² ≤ n ⟨Q_odd⟩ / 2.

Its reflection gives the same inequality for L and Q_even. Take unit vectors throughout. The [finite check](bound.py) constructs the matrices including both edges of a finite preparation window. The proof applies to all finite supports and extends by continuity. Each address has at most 2n occupied triples of one stagger and the local terms are uniformly bounded with at most three distinct outputs. Thus the charge is bounded in each fixed n sector.

## A sum of exactly n differences

For any output word Y and integer k define F_k(Y) as follows.

1. Shift every entry y < k of Y left one place. Leave the other entries where they are. Call the resulting set X.
2. At X evaluate the amplitude of ψ after applying T on every complete even pair starting at or beyond 2⌊k/2⌋. For k odd, the first such pair begins at k−1. That site is empty in X.

The left shift leaves k−1 empty and cannot create a collision. For k sufficiently large F_k gives Rψ. For k sufficiently negative it gives Aψ. Decrease k by one at a time. Write Δ_k = F_k−F_{k+1}. If k is empty in Y, the two shifted words agree. For even k the same suffix gates act. For odd k the only extra gate acts on two vacancies. Thus only the n occupied sites can contribute.

For fixed k, sum |Δ_k(Y)|² over all Y containing k. There are two cases.

* **k = x+1 odd.** The pair (x,x+1) changes from 10 to 01 in the shifted output. F_{k+1} has no gate on this pair. F_k has T. The difference is the 01 amplitude minus the 10 amplitude, divided by 1+i. The common left prefix of Y ends at most at x and shifts to sites ≤ x−1. This includes the case where x itself was occupied. The common right suffix begins at x+2 and is acted on by complete even gates. As Y ranges over the words with k occupied, the exterior runs bijectively over all n−1 tag exteriors. The common suffix is unitary on that exterior. The squared sum is therefore ⟨I−S_x⟩/2.
* **k = x even.** The pair (x−1,x) again changes from 10 to 01. Both amplitudes now include T_x on (x,x+1). The common prefix shifts from sites ≤ x−1 to sites ≤ x−2. The unshifted suffix begins at x+1, with that site either empty or occupied. For both choices the exterior runs bijectively over its allowed configurations. The gates starting at x+2 and beyond again cancel in the squared sum. T_x remains, giving ⟨T_x†(I−S_{x−1})T_x⟩.

Here each squared difference is counted once. The quadratic form of I−S on 10,01 is |ψ₁₀−ψ₀₁|². This includes every adjacency and every internal gap, even between two occupied pairs. Summing both parities gives the **identity**

    Σ_Y Σ_k |Δ_k(Y)|² = ⟨Q_odd⟩ / 2.

Cauchy on at most n differences for each Y proves the inequality. Reflection x ↦ 1−x preserves even bonds and interchanges the two staggered prices. The argument also works on each fixed ordered tag word with passive labels.

## Translation comparison

On the fiber R² = exp(±iK) the norm of (R+L)ψ is 2|cos(K/2)|. Since Q = (Q_even+Q_odd)/2,

    n ⟨Q⟩ ≥ ‖(A−R)ψ‖² + ‖(A−L)ψ‖²
           = 4 − 2 Re ⟨Aψ,(R+L)ψ⟩ ≥ 4(1−|cos(K/2)|).

The fiber statement follows by Fourier transformation of the common two-site translation. One can also use arbitrarily long packets of translated copies. For definiteness, take relative configurations with leftmost site 0 or 1, and the cell number of that site as the Fourier variable. Every operator in the inequality commutes with cell translation and shifts this number a bounded distance. The resulting fiber operators are continuous in K, so the inequality holds at every K. No period eigenvalue enters.

## Independent fragments

A separated channel means a tensor product of two or more nonempty groups on the same infinite path in the limit where the separating gaps diverge. On support windows separated by at least two empty sites no price triple touches both windows. The matrix elements within those windows equal the sum of independent group prices including all triples crossing the individual window boundaries. Extending the windows and their separation gives the noninteracting channel. This comparison is a lower bound for its spectrum. It does not identify a finite distance at which an arbitrary packet has completed scattering.

Group the fragments into masses m and n−m, meaning **tag counts**. For each group the same bound holds even after further splitting. Indeed, for phases a_i of half the individual cell angles chosen with |a_i| ≤ π/2, the chord to exp(iΣ a_i) is at most the sum of the individual chord lengths. Weighted Cauchy gives

    Σ (1−cos a_i)/n_i ≥ (1−cos(Σ a_i))/Σ n_i
                        ≥ (1−|cos(Σ a_i)|)/Σ n_i.

Call the two resulting half angles a and b, each chosen modulo π with nonnegative cosine. Put c = |cos(K/2)| and y = 1−c. Since cos(a+b) ≤ c,

    (n−m) cos a + m cos b ≤ |(n−m) exp(ia) + m exp(−ib)|
                            ≤ √(n²−2m(n−m)y).

Combining with the single-group bound gives

    Q_split ≥ 8y / (n + √(n²−2m(n−m)y))
            ≥ 8y / (n + √(n²−2(n−1)y)).

Independent cell translations diagonalize jointly. The bound is uniform over every division of K and applies to superpositions in that channel. No completeness assumption about the string modes is needed.

## The strict margin

For the lower [exact mode](README.md), set r = √(n²+sin²(K/2)). Its mean price is

    q = 4 sin²(K/2) r / [n(r+n c)].

For y > 0 its ratio to 4y/n minus one is

    c(r−n)/(r+n c) = c sin²(K/2) / [(r+n)(r+n c)] ≤ sin²(K/2)/(4n²)
                  < y/(2n²).

The split floor divided by 4y/n exceeds one by

    2(n−1)y / (n+√(n²−2(n−1)y))² > (n−1)y/(2n²).

Thus the lower mode for n ≥ 2 is strictly below every separated channel whenever K differs from zero modulo 2π. At K = π it meets the universal n-tag lower bound 4/n. At K = 0 the split floor is zero. The high branch at zero momentum has no protection from this argument. A mean alone cannot exclude weight above threshold. The exact mode has sharp price, and a packet requires a statement about its joint price and momentum support.
