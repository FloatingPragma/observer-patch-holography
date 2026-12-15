# Three local letters reveal the pressure contrast immediately

**291 and 290 add their letters modulo three. Does 481 report the sum?**
One setting distinguishes the two [past-price launches](past_price.md) at a stop
where every pair comparison agrees. It attains the largest possible probability
contrast among the 64 triples of the [four existing bases](one_visit.md).

## 2a · One comparison on fresh launches

Use the same supplied preparation, aligned colours and continuing records on
the Level 4 guide 288–291–290–481–483–480, numbered 0…5. Release
`20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
This is a calculated follow-up. Stop at count 1 before A or 2 before B.
Measure each of 123 locally once and compare the three letters later. Use
letters 0,1,2 and ω=exp(2πi/3). For colour row x use these columns.

| Holder | Report | Column |
|---|---|---|
| 291 | a | [x=a] |
| 290 | b | ω^(bx)/√3 |
| 481 | c | ω^(x²+cx)/√3 |

The pass event c=a+b modulo three has probability slope **−√3/297** per t
at both stops. The absolute difference between t=±1/400 is √3/59400,
about .00002916. An absolute probability error below √3/118800 per arm
resolves the sign. This is a precision requirement. It assumes matched
settings and leaves sample size open. Keep all trials.

Conjugate both complex bases, keeping the same letter labels in the conjugated
columns. This uses the other quadratic basis and a reversal of both column
labels. The contrast changes sign. Reflecting the holder order to 432 instead
also reverses the contrast. Repeating any basis on two holders makes the
entire three-letter distribution blind.

## 1 · Exact signal and menu optimum

Let R=S₂₃ S₁₂ on the ordered triple, and D=i(R−R†)/2. Direct contraction
of the dyadic launch gives +81D on 123 and −81D on 432 at both stops,
before division by 33 × 729. On 123 the derivative is D/297. On columns
u,v,w the expectation of D is

    −Im(⟨u|v⟩ ⟨v|w⟩ ⟨w|u⟩).

Completing the square modulo three gives the product i ω^(−(c−b−a)²)/(3√3).
The nine passes all have derivative −1/(297 × 3√3). The eighteen misses
each have half its magnitude and opposite sign. Thus pooling passes attains
total variation. No classical processing of these three letters can do better.

For any three different menu bases the product has modulus 1/(3√3).
Each overlap between distinct Fourier-type bases contributes a factor
±i times a cube root of unity, apart from the modulus, by the same square
completion. There are one or three such overlaps. The imaginary parts
therefore have full or half magnitude. For fixed first two letters their
sum over the third vanishes by completeness. This forces one full and two
oppositely signed half values. Repeated bases give a real product. This
proves optimality within the menu including randomized settings.

For arbitrary fixed local orthonormal bases an upper bound on the absolute
event slope is 3√2/(2 × 297). For fixed u,v with p=|⟨u|v⟩|², the third
letter samples the diagonal of i[uu†,vv†]/2. Its positive eigenvalue is
√(p(1−p))/2, or zero in the degenerate cases. This bounds the sum of
positive entries. Sum over the nine pairs and apply concavity at mean p=1/3.
The menu achieves at least √(2/3) of this general optimum.

## 2a · A pooled bit for arbitrary inputs

Draw one of the 24 ordered triples of distinct bases uniformly on each
copy. Pass exactly when the imaginary part of the product above is
positive. This uses a predetermined table of letter triples. The original
setting passes nine outcomes. Interchanging two bases and their letters
reverses the sign, so half the settings pass nine and half pass eighteen.
Keep the pooled pass probability r. For **any** input,

    ⟨D⟩ = 2√3 (1−2r).

To see this, at one holder each basis supplies a two-dimensional space of
traceless diagonal operators. Mutual unbiasedness makes the four spaces
orthogonal in the trace inner product, exhausting all eight dimensions.
The partial trace of D over any holder vanishes. Its expansion therefore
uses only tensor products of three such spaces. Projecting onto each
setting simply keeps the diagonal in that product basis. The 40 repeated
settings give zero. For each remaining setting let E be its pass projector.
Its contribution is (b I−3E)/(6√3), with b=1 for nine passes and b=2
for eighteen. Summing proves the formula. The [test](test_three_bases.py)
also checks the complete operator.

All 24 settings are necessary for this arbitrary-input inference using
only local letter measurements in this menu on separate copies. Each
omitted setting leaves a nonzero component of D orthogonal to all retained
effects. Small changes in opposite directions along that component about
the uniform input leave all retained probabilities fixed and change ⟨D⟩.
For the original two launches one setting suffices. Pooling preserves
their full contrast. Absolute error ε in r costs at most 4√3 ε in ⟨D⟩.

## 2a · Which reading follows?

The [ordered score and vertex pressure](overlap_pressure.md) change together
here. On 123 the score slope is −4/99 at count 1 and +4/99 at count 2
because the ordered correction changes orientation. The physical comparison
uses three local reports. On arbitrary inputs add the separate far-pair
odd rate p₁₃ to +⟨D⟩ for B or −⟨D⟩ for A to obtain the vertex pressure.
Adding p₁₂ and p₂₃ gives the ordered score. These means need no coherent
terminal exchange. The [joint pressure meter](pressure_algebra.md)
also recovers individual score frequencies from its trials. No geometry
is assigned to either comparison.

[Check all settings and both contractions](test_three_bases.py)

~~~sh
.venv/bin/python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.openwave.row_26.test_three_bases
~~~
