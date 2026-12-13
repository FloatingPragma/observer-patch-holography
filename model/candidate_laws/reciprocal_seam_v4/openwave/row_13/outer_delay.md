# Can a longer comparison supply the missing price?

**Two sweeps give a conserved reading that reaches across the required span. Any real linear combination of the one- and two-sweep return quadratures must miss at least one separated mean by more than .00132 radians per sweep.** This tests a finite family of prices against the isolated calibration.

[Twelve preparations](outer_pair.md) · [Calibrated reference](../row_15/second_mean.md) · [Direct visits and error check](test_outer_delay.py)

## What the holders measure

Use the same [outer tests](outer_pair.md#what-is-measured) on the twelve holders from 1557806156 to 1557806862. The Level 202 wiring comes from 20261203-electric-seams-v1, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated follow-ups. Supply the same coherent separated inputs, phase reference, parked faces and zero exterior. Each holder counts four continuing records per joined sweep U including waits.

Compare the release with a matched bypass on fresh copies after one or two sweeps, with all electric writes included. A phase z on the moving arm gives plus rate (1 + Re(z⟨Uᵏ⟩))/2. Keep every attempt. For z = 1, −i recover both quadratures. Use the four means in each test to form D(X) exactly as in the [fragment comparison](outer_pair.md#what-is-measured). The test propagates all twelve inputs on the full 415,800-dimensional sector. The last two columns are in radians per sweep.

| Test | a = D(Re U²) | b = D(Im U²) | D(T₂(i)) | D(F) |
| --- | ---: | ---: | ---: | ---: |
| Right | .00054467717 | .00104581305 | −.000000329936 | .00276827 |
| Left | −.00013046390 | −.00051686852 | .000000282789 | .00236102 |
| Right, second | −.00016675053 | .00125477213 | −.000001103753 | .00075939 |

For the [two-sweep reference](../row_15/second_mean.md#what-the-two-copies-measure), the electric and odd-exchange calibration gives c₂ ≈ .0007649555 + .0008630153 i. The signed price T₂(i) has mean Re(i⟨U²⟩c₂*), hence D(T₂(i)) = Im(c₂) a − Re(c₂) b. Given c₂, one port setting per preparation at z = i c₂*/|c₂| and gain |c₂| on twice the plus rate minus one suffices. A record distinguishing the arms would give a flat half rate. This conserved correlation with the reference is one component of the calibration. It does not measure the full conserved duration on these inputs.

## Why a single sweep gives zero

For each pair y,z put u = S U z, v = S U† y, where S is the separated question. Write C(X) = ⟨y|X|u⟩ − ⟨v|X|z⟩, so D(X) = Im C(X) for a Hermitian X. Both terms of C(U) equal ⟨y|U S U|z⟩. For U† the terms become ⟨Uy|S|Uz⟩ and ⟨U†y|S|U†z⟩.

Before the final forward bridge the two halves retain their stocks and colour determinants. The final S question there reduces to a diagonal effect on seats 5,6 and their cut. Two occupants fail, two vacancies pass and with one vacancy only staying can preserve the stocks. In reverse the initial bridge acts on two vacancies and the final S test reduces to the vacancy question. Pull either effect through the three internal layers. Each disjoint turn acts only on its two labels and link reading. Waiting electric phases are diagonal on their own links. Thus the support can reach at most three additional seats on either side. At 0 or 11 the two inputs differ in upper occupancy, outside the support. Both matrix elements vanish. This proves zero on Re U and Im U, independently of precision. A scalar also gives zero.

## A coefficient-independent test

Allow arbitrary real coefficients of I, Re U, Im U, Re U² and Im U². One may also add any conserved sum on at most **five** consecutive holders per term, including arbitrary independent half terms, because all three [outer contrasts](outer_pair.md#why-a-correction-near-the-bridge-fails) vanish for that class. The resulting vector of three contrasts lies in the plane spanned by a and b. There is no bound on either coefficient. An unknown common phase per delay rotates its two quadratures in the same plane.

The normal n = b × a has all entries positive, approximately (.24989,.85784,.14509) × 10⁻⁶. Divide by the sum of its entries to get weights λ. The weighted sum of candidate contrasts is zero. Every F contrast is positive.

* Allow absolute error 10⁻⁷ per return probability, 10⁻⁶ per supplied norm and 10⁻⁶ per F mean. The two norms in each test sum to less than 1.576 including errors. Since each quadrature lies in [−1,1], the error per component of a or b including rounding is below δ = 2.4 × 10⁻⁶.
* Each normal component then moves by at most 4(.00126)δ + 2δ² < 1.25 × 10⁻⁸. Recompute the normal for the perturbed readings. Its normalized entries still exceed .18, .65 and .10 respectively. Each F contrast costs at most 22.1 × 10⁻⁶ including rounding by the [outer budget](outer_pair.md#precision-and-scope).
* If every candidate mean differed from F by at most e, each contrast would differ by at most 1.576 e. Weighting gives 1.576 e ≥ Σ λᵢ Dᵢ(F). Even using all three weight lower bounds and subtracting all F errors gives e > .00132.

For the calibrated T₂(i) comparison the [earlier allowance](../row_15/second_mean.md#precision) of 10⁻⁸ per component of c₂ gives less than 1.6 × 10⁻⁸ error per inferred mean from the two quadratures. Adding the norm errors gives less than 2.8 × 10⁻⁸ per contrast, resolving all three. Direct estimates on the randomized reference need their own sampling precision.

The bounds assume the exact separated preparations, common phase convention and registered sweep. They do not cover independent phase errors between inputs, arbitrary higher delays, additional readings within a sweep phase, or every price of span seven. A binding energy and a rest mass remain open.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_outer_delay" "$p.test_outer_pair"
~~~
