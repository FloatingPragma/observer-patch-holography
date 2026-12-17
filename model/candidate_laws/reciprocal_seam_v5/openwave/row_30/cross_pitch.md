# OW-30 · Can the two frequencies drift together?

**2a · A charge comparison between wavelengths.** The [one-receiver test](README.md)
measures half the separation of two phases per return. Both could shift by
the same amount at a given pitch without changing that rotation. Put the
moving wave and the zero-gradient wave on **one copy** and compare their
sum at two named detectors on separate preparations. The difference of the
two phase centres is below $10^{-7}$ rad per return at each tested gradient
for $10^{-9}$ absolute rate errors and calibrated preparations. This fixes
the short phases about one common reference within each background.

[Code](cross_pitch.py) · [Charge probabilities](cross_pitch.json) ·
[Checks](test_cross_pitch.py) · [Holographic World](https://ldc.floatingpragma.ai/v5/?mode=world)

## Which readings?

**2b · Registration.** Use the same [shot 0](../../cloud/receipts/level202-r13952/manifest.json)
of `20261216-v5-r13952-02`, with the manifest digest in the receipt.
[World admission](../world/frames.py) checks the twelve origins. Within
the registered comparison table each of seven receivers in each of four
charts can identify **1597150790** and **1597150796** by its own opening
count and spatial triple. The triple alone can coincide. Keep the isolated
guide, two links per echo-calibrated cell and the matched continuing
records from the earlier test. Opening counts supply no elapsed time.

**2a · Prepared follow-up.** Use the [same v5 release](../../SPEC.md#release-and-detection),
a single 5 among 4s, and the earlier held exterior for either field.
On fresh copies use just the even seats for 790 or just the odd seats
for 796 immediately after the first A. In cell $j=0,\ldots,5$ the amplitude
there is proportional to

$$
G_s(j)(-1)^{j-3}\left[e^{ik(j-3)}+\lambda\right],
\qquad \lambda\in\{1,i,-i\}.
$$

Here $G_s(j)$ and the inverse first A at preparation are as in the
[original comparison](README.md#how-the-single-site-decoder-works). Supply
the coherent link dressing and relative phases. No controller acts after
launch. The designated receiver asks if the negative charge is home after
1, 4, 7 or 10 continuing writes. Each stop uses a fresh release. These
are computed follow-ups at World origins, separate from the opening archive.

## What fixes the missing phase?

For a fixed seat parity $s$ divide its terminal rate at $3n+1$ by its own
count-1 rate at the same $\lambda$. Write the three ratios as $r_1,r_i,r_{-i}$.
This removes the normalization of the overlapping launch profiles. If
$A,B$ are the corresponding diagonal return amplitudes for pitch $k,0$,
then $r_\lambda=|A+\lambda B|^2/|1+\lambda|^2$. In particular

$$
C_s=A\bar B=2r_1-(r_i+r_{-i})/2+i(r_i-r_{-i})/2.
$$

Write the local two-component transfer as $e^{i\phi_k}M_k$, with
$M_k$ special unitary of positive trace $2\cos\omega_k$. The diagonals
of $M_k^n$ are conjugates with real part $\cos(n\omega_k)$ and imaginary
parts of magnitude at most $|\sin(n\omega_k)|$. Consequently

$$
C_0+C_1=2 e^{in(\phi_k-\phi_0)}
\operatorname{Re}\left[(M_k^n)_{00}\overline{(M_0^n)_{00}}\right].
$$

The real factor inside is at least $\cos(n(\omega_k+\omega_0))>0$ through
$n=2$ since $\omega_k<.31$, $\omega_0<.11$. Thus the argument at the first
return gives the common shift modulo $2\pi$. The second tests its doubling.
For both seats the required cells lie in 1 through 5 through these returns.
Only the initial contents of cell 5 are needed at the rightmost extent.
By count 10 the endpoint can enter.

## Prediction and failure

From the earlier [single-pitch rates](wave.json) alone compute the rotation
$O=T_1^{-1}T_2$ in the original convention. For $c=\cos\omega$ the first
diagonal of $M$ is $a=c+i(O_{12}-O_{21})/(4c)$ with one-based indices,
by expanding the Pauli rotation. Its next two values are $2ca-1$ and
$(4c^2-1)a-2c$ by Cayley–Hamilton. Use these and their conjugates in the
rate formula with zero relative centre drift. The only new inputs are the
three count-1 rates per detector and setting.

* On both fields and eight nonzero signed pitches all **192** held rates
  at 4 and 7 agree within $10^{-12}$. For example at $f=-1,k=.1$ the two
  first-return products are $.9981262\pm .0499446i$.
* As an alternative bulk response, multiply the moving transfer by
  $e^{ik}$ per return. It preserves each single-pitch rotation but misses
  at least one rate by over .004 at each setting and stop. This control
  tests the information in those rotations. It need not preserve the
  original sharp localized calibration or obey the registered generator.
* Keep the actual generator and extrapolate to 10. At **every** setting
  the largest rate error exceeds .039. The apparent phase exceeds .007
  in magnitude, outside the interior argument's domain.

The count-1 probabilities exceed .144. The direct ratio is at most 1 and
the two quadrature ratios at most 2 in the interior. For absolute errors
$e=10^{-9}$ the product error is at most $\sqrt{7^2+3^2}e/(.144-e)$.
Both sums have magnitude above 1.54, giving the stated angle bound.
Adding this to the [earlier frequency uncertainty](test_wave.py) leaves
either short phase $\phi_k-\phi_0\pm\omega_k$ squared within .026% of
$\delta^2+c_{\rm guide}^2 k^2$ through $|k|=.1$ on this menu. Both still
miss by over .48% at $.4$. The error budget assumes stable relative phase,
matched timing and the two-component interior. It covers numerical rates,
without an archive shot-count claim. A pitch-independent offset and whole
turns remain invisible. No absolute rest energy, proper unit, independent
3D speed or long-range propagation follows.

Run `python -m model.candidate_laws.reciprocal_seam_v5.openwave.row_30.cross_pitch`
and `python -m pytest model/candidate_laws/reciprocal_seam_v5/openwave/row_30` from the repository root.
