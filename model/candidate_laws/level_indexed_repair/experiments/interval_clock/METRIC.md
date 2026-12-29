# How much freedom is left in ten clocks?

The [measured returns](README.md) on level-indexed repair v0.1
give a relative calibration under a stationary travel hypothesis.
The final law remains open.

## 2b · Start with arbitrary increasing dates

Label the three arms Aᵢ, Bᵢ, Cᵢ. In either direction the observed
round trips take the following numbers of local turns.

| Pair | O Bᵢ | O Cᵢ | Aᵢ Cᵢ | Aᵢ Bᵢ | Aᵢ Bⱼ for i ≠ j |
|---|---:|---:|---:|---:|---:|
| Turns | 5 | 3 | 1 | 1 | 9 |

The table holds on the five ordinary or reversed exposures. In the
extension each receiver uses closes 1 through 16. Write tᵤ(k) for
any strictly increasing local dating. Suppose that at every measured
start the elapsed time for a return to u through v is

    tᵤ(k+d) − tᵤ(k) = D(u,v) + Pᵤ + Qᵥ.

D is a symmetric metric in round-trip units. P and Q are nonnegative
fixed costs of initiating and answering. No common origin is needed.
The contact metric with unit steps and zero costs supplies one solution.

Subtract consecutive starts. For a link of length d this equates the
turn durations at k and k+d whenever both occur. Each arm station
has a link of length one. At O the jumps by three and five connect
all fifteen turns. Thus each clock has constant duration sᵤ over the
observed window. [Exact reader](metric.py) verifies the connections.

## Compare rates without knowing the delays

Write o, aᵢ, bᵢ, cᵢ for the durations and h = P − Q.
Reversing the direction gives

    F(u,v) = d(sᵤ−sᵥ) − hᵤ + hᵥ = 0.

For distinct i and j the four-link differences give

    F(Aᵢ,Bⱼ) − F(Aᵢ,Bᵢ) − F(O,Bⱼ) + F(O,Bᵢ) = 4(2aᵢ−bᵢ−bⱼ)
    F(O,Bᵢ) − F(O,Cᵢ) − F(Aᵢ,Bᵢ) + F(Aᵢ,Cᵢ) = 2(o+cᵢ−2bᵢ).

Choosing both possible j for each i makes all b equal. All a have the
same value r, and cᵢ = 2r−o. The reciprocal system has rank 17 in
twenty variables. It still permits o to differ from r.

A direct return cost is at most the sum along any directed path with
the same ends. The distance obeys the triangle inequality and each
interior endpoint adds P+Q. The paths O Cᵢ Aᵢ Bᵢ and Aᵢ Cᵢ O Bⱼ give

    5o ≤ 3o+cᵢ+r,         9r ≤ r+3cᵢ+5o.

These imply o ≤ r and r ≤ o. **All ten rates agree.** Equality
forces zero costs at O, Aᵢ and Cᵢ. At each B the two costs agree
and may remain positive. No absolute unit follows.

## Can the measured returns be straight Euclidean ranges?

The distance between distinct A stations is at least the difference
of their distances to Bⱼ, namely 8r. Every A lies within 4r of O
through its corresponding C. For Euclidean vectors xᵢ from O to Aᵢ,

    sum over i<j of |xᵢ−xⱼ|² = 3 sum |xᵢ|² − |sum xᵢ|².

The left side is at least 192r² and the right at most 144r². This
excludes straight Euclidean ranges in every dimension for the stated
model. A graph with branching paths still works. The inference does
not establish gravitational curvature.

## Allow a separate error on every return

Even with irregular tick durations we can use the same inequalities.
Let U(d) be the uniform average over offsets 0 through d−1. For each
station take sᵤ to be the mean of its fifteen successive durations
with weights given by the convolution U(1) U(3) U(5) U(9). For
a link of length d average its window equations over starts using
the other three factors. Each window sums d durations. The result
on the left is exactly d sᵤ. The right retains the same absolute
error bound e. The reader checks all fifteen coefficients separately.

Normalize the mean of the three a to one. Each F has magnitude at
most 2e. The four-link identities imply

    |2aᵢ−bᵢ−bⱼ| ≤ 2e,    |o+cᵢ−2bᵢ| ≤ 4e.

Exchange i and j to get |aᵢ−aⱼ| ≤ 2e. Hold i fixed and change j
to get |bⱼ−bₖ| ≤ 4e. Subtract the mean diagonal F(Aᵢ,Bᵢ) from the
mean cross F(Aᵢ,Bⱼ). The difference is 8(1−mean b), bounded by 4e.

The radius of Aᵢ is therefore at most

    3 min(o,cᵢ) + aᵢ + 2e ≤ 3bᵢ + aᵢ + 8e = Rᵢ.

The mean R is at most 4+19e/2 and each R differs from its mean by
at most 28e/3. Average the directed lower bounds on Aᵢ to Aⱼ using
the difference of the distances to Bⱼ. The endpoint costs cancel
in the average. The mean separation is at least 8−2e. The Euclidean
identity and the mean-square inequality would require, for e ≤ 1/20,

    (8−2e)² ≤ 3[(4+19e/2)² + (28e/3)²].

At 1/20 the two sides are 6241/100 and 58301/960, in the wrong
order. Smaller errors strengthen the exclusion. This is a required
absolute tolerance in units of the mean A turn. The trial supplies
no independent bound on physical delays or clock error.
