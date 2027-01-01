# A positive transfer on N’s paid inquiries

**Observer 33358336 can read a changing three-valued quantity that passes both time-reflection tests at every lag.** Two such readings separately pass even their mixed two-point tests. Together, in the same observer's book, they reveal a third reading whose first centred correlation is negative. Here we can identify exactly which sets of answers pass.

## Observer, clock and preparation

Use [the four workers](../README.md) on either bounded Level 202 mounting. Begin uniformly over the 54 recurring settings. Keep the six exterior buyers passive and retain every payment. Give N six successive grants, each cleared before the next. Then repeat the following procedure.

* Give one unit at a site chosen independently and uniformly from N, W, P and Z. Clear it.
* Give N six successive units as before. Count this completed inquiry as one step.

The grants, donor distribution, initial distribution and starting appointment are supplied. N reads its own issues and receipts in order. It receives no donor list or block boundaries. At the opening appointment its first twelve entries, including three receipts, determine the initial setting. The [checker](check.py) verifies these words and their matching tickets in both sets of [deposited records](../books.json.gz). Six grants at N restore every recurring setting.

For the subsequent inquiries the checker uses the measured contacts and the single affordable payer rule. It calculates all four possible words at each of the 54 starts. Given the previous setting, none is the prefix of another. Thus N can identify each answer from its uninterrupted book, including where to start reading the next one. These 216 predictions were subsequently checked at the first position in the [complete three-block tour](README.md). The one-block random drive here remains a separate ensemble. Their lengths are 3, 4, 5 and 6 of N’s new receipts in 135, 60, 15 and 6 cases. Counting complete inquiries gives a local event index. No equality of elapsed times or of receipt counts is assumed.

## One positive process, and a product that fails

Write a, b for the [two recovered readings](../SECTORS.md), modulo 18 and 3. Each inquiry translates them by one of (3,0), (1,1), (1,−1), (7,0). These four permutations preserve the uniform distribution. The six N grants add (18,0), which vanishes. The reading b therefore stays put with probability 1/2 and reaches each other value with probability 1/4. This holds given the full previous setting and every earlier answer.

Its transition matrix has entries (1 + δᵢⱼ)/4. This symmetric matrix fixes constants and multiplies every centred contrast by 1/4. The resulting stationary process is reversible. Reflection about a reading gives an average of squared conditional means of any future statistic, by independence of the two sides given that reading. Reflection between consecutive readings gives the quadratic form of this positive matrix on those means. Replacing the matrix by its complement against the identity is positive as well. The same argument covers arbitrary finite words of the projected process. For example, the probability of repeating an answer after k inquiries is (1 + 2·4⁻ᵏ)/3.

The same transfer holds for a+b and a−b modulo 3. All three readings and all their centred linear contrasts have mixed lag-k correlations equal to 4⁻ᵏ times the corresponding equal-time products averaged over starts. Yet b and a+b together give a modulo 3. That reading stays fixed with probability 1/4 and advances by one with probability 3/4. There is no reverse step. Every real centred contrast of a modulo 3 has lag-one correlation −1/8 times its variance. In particular the centred indicator of agreement with a specific value fails reflection between inquiries. Two-point tests restricted to the original contrasts would miss the failure of their joint reports.

## Which reports pass at every lag?

Assume the report is a deterministic function of the recovered setting, each possible answer can be tested, and reflection fixes the answers. Consider all 54 Fourier characters

    χᵣₛ(a,b) = exp(2πi(ra/18 + sb/3)).

The transition is diagonal in this orthonormal basis. For ζ a primitive eighteenth root its eigenvalues are

    4λᵣₛ = ζ^(3r) + ζ^(r+6s) + ζ^(r−6s) + ζ^(7r).

The checker compares each sum with its conjugate in the integer basis 1,ζ,…,ζ⁵ using ζ⁶ = ζ³−1. The basis is independent since the primitive eighteenth root has degree six. This also follows by applying Eisenstein at 3 to the ninth cyclotomic polynomial after shifting its variable by one, then replacing the primitive ninth root by its negative.

| r | s | λ |
|---|---|---|
| 0 | 0 | 1 |
| 9 | 0 | −1 |
| 0, 6, 12 | 1, 2 | 1/4 |
| 3, 9, 15 | 1, 2 | −1/4 |

Every other eigenvalue is nonreal. For any real report contrast f the autocorrelation at lag k is the sum of λᵏ weighted by squared Fourier coefficients. A positive one-step representation requires these same moments to come from a positive measure on [0,1]. Let p be the product of (x−λ) over the distinct eigenvalues. It is real and the moment functional gives zero on p². The measure must be supported on its real roots in [0,1]. Uniqueness of the weights on a finite set of distinct nodes follows by polynomial interpolation, including the nonreal nodes. Since squared coefficients cannot cancel, only the seven characters with λ in [0,1] may occur.

Equivalently, every answer indicator must depend only on a modulo 3 and b, with its sum over b independent of a modulo 3. On this three-by-three table each nonempty answer occupies the same positive number of cells in every row. There are at most three different answers. A maximal report assigns each of its three answers once per row. Fixing the first row to name the answers gives 6² = 36 maximal reports. Every smaller report is a pooling of one of these. Conversely each allowed contrast contracts by 1/4 after centring, so all these reports have the positive projected transfer above or a pooling of it. The checker tests the transitions of all 36 reports from every setting.

## What the decay measures

Changing only the supplied donor distribution changes the answer. With probability p each for W and P, b has centred eigenvalue 1−3p. Giving every grant to N freezes b. Choosing only W and P equally makes it negative. The decay therefore identifies a property of this driven measurement protocol. It gives one common decay factor. The [two-factor test](README.md) changes the drive. Neither experiment establishes a quiet-state spectrum or a frequency in physical seconds.

Run `python3 -IBS check.py` with Python 3.11 or later.
