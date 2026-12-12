# Can the OW-13 separation price protect these moving groups?

**The same preparation cannot give both recorded readings.** In the
[OW-13 release](../../row_13/contrast_floor/README.md) an almost perfect
exchange score makes separation expensive on the complete small sphere.
That score requires the exceptional weak label to be almost equally
likely in all three triples. On [the moving low line](README.md) it is
overwhelmingly likely to be in the middle. This is precisely what makes
the neutral centre read positive.

## One check to distinguish the preparations

Keep the nine occupied ranks, three alternating tests and return reading
fixed. Compare the [cyclic launch](../../row_13/uniform_source/README.md)
before energy selection with copies prepared on the lowest guide line.
Read each triple's outward charge on terminal copies. For N, the triple
with the upper weak label reads +2/3 and each other triple reads −1/3,
in units of e. Let p be the frequency of that exceptional reading in
the middle. The mean middle charge is p−1/3. For P count the exceptional
lower instead, giving mean 2/3−p.

The cyclic launch gives p=1/3 and zero mean N centre. At full electric
duty with one internal vacancy allowed, the guide gives p=.971386 for
N and .993225 for P. On separate copies use the OW-13 exchange test
without reading the charges first. Equal weights allow its high score.
The measured guide weights exclude it even with perfect phase control.

## Why the score cannot reach the threshold

Write p₁,p₂,p₃ for the three exceptional-label frequencies and p=p₂.
In the [original scoring rule](../../row_13/contrast_floor/README.md#what-the-observers-can-compare)
each word has six possible colour–weak exchanges inside the triples.
Their total contribution is at most six. For a move of the exceptional
label from i to j, each interference length is at most the geometric
mean of the two word probabilities. Matching the words by the exchange
and using Cauchy–Schwarz gives at most √(pᵢpⱼ) in each direction, even
when summing over placements. Thus

    S ≤ 6 + 2 Σᵢ<ⱼ √(pᵢpⱼ) = 5 + (Σᵢ √pᵢ)²
      ≤ 5 + (√p + √(2(1−p)))² = 8 − (√(2p) − √(1−p))².

Since √(2p)+√(1−p) ≤ √3, a score at least 7.999999 forces
|p−1/3| ≤ √(10⁻⁶/3), less than .000578. The full-duty one-vacancy
scores are bounded above by 6.500170 N and 6.238803 P. All eight guide
cases are below 7.001. Reweighting the exchanges changes the score and
would require its own separation proof.

This excludes applying that particular price bound to these lines.
The earlier [fixed pair prices](../../row_13/uniform_release/README.md)
also require different readings. A middle-triple pair product in raw
thirds averages (6p−5)/3 for N and (1−6p)/3 for P, since each of three
positions is equally likely for the weak label. The values here are
+.276105 and −1.653116, against −1 and −1/3 in the uniform release.
Free field comparisons in that release keep the occupied singles quiet.
They supply no independent measurement of the guide's inertia.

Run `python3 -B nontransfer.py` in this directory. The check uses the
[two guide widths](readings.json) and the [OW-13 threshold and actual
deficits](../../row_13/contrast_floor/readings.json). It allows 10⁻⁸
for displayed probability rounding and checks the bounds by rational
squaring. This allowance covers display rounding only.
