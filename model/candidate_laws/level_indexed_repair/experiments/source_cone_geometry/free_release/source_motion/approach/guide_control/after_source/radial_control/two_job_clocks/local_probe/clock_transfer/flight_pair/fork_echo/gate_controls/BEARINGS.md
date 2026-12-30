# The direction of the first answer

At Y’s first marked issuing visit, purchase the six work distances between Y and its three neighbours O, F and P, including all neighbour-to-neighbour distances. Continue separate copies so the purchases do not steer the signal. Each survey has a blank and four independent buyers. Run both doses, 96 and 192 grants per buyer, at K21 and K39 on all 32 matched preparations. The reader locates the first marked issue in Y’s own original journal and checks its peer's signed receipt, its absolute entry number and the end of Y’s issuing visit. [Acquisition](ports.py) · [Signed tickets and measured angles](bearing.py)

| Fixed ring, 222, long first flight | O's marked request byte | Y’s received byte | First exit at K21 | First exit at K39 | Angle between those two doors on the 192-grant survey, at the two respective cuts |
|---|---:|---:|---|---|---|
| Vacant C | 186 | 189 | F | O | 75.29°, 75.43° |
| One unit at C | 250 | 253 | P | F | 75.41°, 75.50° |

Given the incoming O port, the complete query and the source inventory, Y can still issue in different directions. The variation is resolved on each of its two issuing visits. Allowing all six measured lengths independent 1% errors leaves both door separations greater than 72°. To check that margin, let a and b be the squared distances from Y and c the squared distance joining their endpoints. The cosine comes from (a+b−c)/(2√ab). Even maximizing the numerator and minimizing the denominator over independent length errors gives a cosine below 0.3.

In the 222 program the source-dependent door changes at both openings admit a particularly simple geometric account at this precision. In each measured frame keep all three radial lengths. Each of the three opposite lengths can move less than 1% to put all pairwise direction cosines exactly at 1/4. This gives an actual three-dimensional frame since its unit Gram matrix has eigenvalues 3/2, 3/4 and 3/4. Cycling O to F, F to P and P to O is a rotation of those directions. It maps both vacant first exits to their occupied counterparts. The fit concerns these enrolled directions and their errors.

An independent funding control distinguishes this account. On the same ring with 233 funding, occupation sends the vacant exit F to P at both K10 and K16, yet leaves F at F at K21. This holds on all four science-flight preparations. One fixed reassignment of the three door labels fails under that program. On the bypass, changing the source preserves the first exit at all four openings. The observations establish an angular response that depends on which opening and funding the observers use. A gravitational interpretation still needs an independent propagation and angular standard. [Timing measurements](README.md)

For the native purchase replay run `python3 -IB ports.py 21` and `python3 -IB ports.py 39`. The independent signed-book replay uses `python3 -IBS bearing.py`. The funding and bypass comparisons are checked by `python3 -IBS read.py`.
