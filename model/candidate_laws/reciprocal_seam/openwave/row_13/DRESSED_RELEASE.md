# Can the receiving cell recover a three-colour singlet through one gateway?

On Bernhard's three-cell Level 202 aperture, the receiving owner can read all three singlet constituents on one face after a release through the source's only gateway. At material exposure 16, the calculated probability of finding all three at the receiver is about $5.90\times10^{-10}$. Its triangular part is about $4.40\times10^{-13}$. Both calculations retain the signed electric current written by every hop. The corresponding material-only Hamiltonian gives exactly zero at every exposure. Every path to the receiving cell passes through a configuration with a separated constituent. [Archived three-cell survey](../row_12/colour_string_tests/separation-work.json) · [Calculated receiver records](dressed-release.json)

## Preparation and receivers

The enclosed owners are 48006007, 48006002 and 48006004, in that order. Each has twelve ports. In the combined numbering the gateways are $1$–$14$ and $20$–$34$. Stock the first owner's first internal triangular face avoiding the mouth, ports $0,5,11$, with a normalized antisymmetric red–green–blue word. The other ports start vacant. The second owner reads its twelve ports together, first accepting any complete triple and then retaining only triangular ones. This is a commissioned three-stock singlet on the surveyed gateways. The separately tested $uud$ and $udd$ tags contain additional stocks. [Source construction and material release](../../particles/COLOUR_RELEASE.md) · [Tagged composite preparations](tagged_composites.py)

The material generator is Bernhard's sum of squared load differences with weight eight and the odd full-exchange projectors. For three occupied ports $s$, let $b$ count occupied–vacant edges and $i$ count occupied–occupied edges. In the colour singlet the diagonal of $2H$ is $17b+2i$. A hop to a vacancy replaces one address in the sorted triple and contributes minus the sign of the permutation sorting it again. The charged swap writes one third on that seam. On the lower-address mouth the signed increment is $-1$ when the stock exits and $+1$ when it enters. The initial electric word is sharp and all readings below are changes from it. The generator includes the write and its inverse. The electric face clock is held and the meter gives material exposure in inverse exchange units. The sharp priors and release clock do not represent an archived baryon decay. [Original binding meter](../../particles/COLOUR_BINDING.md) · [Charged exchange](../../electric.py)

## What survives the reflection

Reflect the first cell, exchanging ports 0 and 5, fixing 11 and the mouth, and leaving both other cells fixed. The bare material Hamiltonian commutes with this reflection. The emitter acquires a minus sign, and any complete receiver triple has positive spatial reflection parity. All bare complete amplitudes therefore vanish. With electrical writes the reflection also permutes and reorients the seam readings. Distinguishable final words are orthogonal. An owner who reads only the material on the dressed release sums their probabilities. Coherent addition of their amplitudes reproduces the separate bare cancellation.

The first crossing of the gateway vacates its source mouth. At that cut the arriving stock has no occupied source-side neighbour. The program checks all 20 connected source triples that contain the mouth. Restricting the generator to connected occupied triples blocks complete transit at every exposure. An intact terminal face is therefore evidence of recovery at the receiver. It does not establish an intact transit history.

For each target class, reverse breadth-first search over all $\binom{36}{3}=7140$ material triples gives the minimum remaining number of hops. At order $n$ we discard a prefix of $k$ factors only when even $n-k$ further hops could not reach a target. Every diagonal, both hopping directions and all coherently cancelling histories with the same final material and current word enter the integer calculation. The table gives the leading coefficient of $\langle s,w|(2H)^n|F,0\rangle$. The squared norm is the sum of its squared integer coefficients.

| Receiver | Possible port triples | Shortest hop count | First nonzero order | Triples at this order | Field words | Squared norm |
|---|---:|---:|---:|---:|---:|---:|
| All three at the second owner | 220 | 9 | 12 | 35 | 4,320 | 157,308,750,720 |
| All three on one face there | 20 | 9 | 12 | 5 | 960 | 34,957,500,160 |

With three identical red stocks all shortest hopping histories have the same sign. The order-nine control admits 1,760 histories into ten complete triples, including 880 into five triangular ones. For the singlet, the divergence of a final word identifies its occupied triple relative to the source. Distinct receiving triples therefore have disjoint sets of words. The spatial–field Schmidt ranks of the two leading projected vectors are 35 and 5. Each of the five triangular outcomes has 192 words of squared norm 6,991,500,032.

## A signed terminal reading

On receiver ports 2, 3 and 4 (combined addresses 14, 15 and 16), a particular reading on eight seams gives coefficient $-924$. The nonzero lower-mouth currents, in thirds, are

| Seam | 0–1 | 0–5 | 1–9 | 5–9 | 5–11 | 14–15 | 15–16 | 1–14 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Reading | −2 | +1 | +1 | −1 | +1 | −2 | −1 | −3 |

Their absolute values sum to twelve. At that order each labelled route must use only these oriented hops with exactly the listed multiplicities. An independent vacancy-constrained enumeration keeps red, green and blue addresses in fixed label order. It finds 570 even and 1,494 odd final assignments, counted with their path multiplicities. Their signed difference reproduces the matrix element.

The parities of just seams 0–1 and 14–15 divide the 192 words at this triangle into four receiver bins. With the full field retained their squared norms are 2,310,483,384, 2,933,141,640, 770,161,128 and 977,713,880, in binary order with 0–1 as low bit. Coherently summing the amplitudes in those bins instead gives $(-12056,12056,12056,-12056)$. In the independent material generator with a sign on every crossing of a selected seam, the four coefficients for neither sign, either single sign and both signs are $(0,0,0,-48224)$. This comparison tests the signed routing. It uses a different field reference from the sharp-field read. [Independent sparse-matrix check](test_dressed_release.py)

The same eight-link reading has a strictly positive probability at the explicit exposure $t=1/8192$. Subtract $114I$ from $H$ to remove an overall phase. The maximum absolute row sum is 39. In an order-$12+m$ contribution reaching the stated word we can mark the twelve required signed hops. There are at most $\binom{12+m}{12}N$ placements and orders, with $N=12!/\prod_e|w_e|!=19{,}958{,}400$. At a specified oriented seam there is at most one hop from a given triple with absolute weight $1/2$. Each unrestricted factor costs at most 39 in the absolute sum. Because the matrices are real, only even $m$ enter the real part after the scalar shift. In units $t^{12}/(2^{12}12!)$, the error against 924 is bounded by $N[\cosh(39t)-1]$. Using $\cosh(x)-1\le x^2/[2(1-x^2/12)]$ here gives a squared-amplitude lower bound above $1.516\times10^{-113}$. The receipt supplies its exact rational value. This bound proves accessibility; it cannot resolve the probability at exposures of order one.

## Finite-exposure probabilities on the sharp field

For a fixed triple, the amplitudes on integer field words have a Fourier series over one angle per seam. A native hop of current $d$ on seam $e$ contributes its material entry times $\exp(-i\theta_e d)$. Parseval gives the sharp-input material probability by averaging the squared modulus of this finite material propagator over uniform angles. Site-dependent phase choices cancel in that probability, leaving 57 independent graph cycles among 92 seams. This exact representation includes all winding histories and retains the full field when computing the reduced material probabilities.

| Material exposure | Receiver | Estimated probability | Monte Carlo standard error | Simultaneous 99% lower limit |
|---:|---|---:|---:|---:|
| 4 | Complete | $2.724\times10^{-14}$ | $6.96\times10^{-15}$ | $5.1322\times10^{-15}$ |
| 4 | Triangular | $2.894\times10^{-15}$ | $5.57\times10^{-16}$ | $8.2506\times10^{-16}$ |
| 16 | Complete | $5.900\times10^{-10}$ | $6.45\times10^{-11}$ | $2.7794\times10^{-10}$ |
| 16 | Triangular | $4.397\times10^{-13}$ | $3.35\times10^{-14}$ | $2.4281\times10^{-13}$ |

Each entry averages the same 48 independently drawn angle vectors under the declared pseudorandom sampling model. The empirical standard error describes integration scatter. The lower limits integrate the positive part of the empirical survival function minus $\sqrt{\log(8/0.01)/(2\cdot48)}$, using the Dvoretzky–Kiefer–Wolfowitz inequality and a union bound over the four panels. The cutoff at Chebyshev order 769 bounds the omitted vector norm uniformly by $1.06\times10^{-28}$. This follows from the Bessel contour bound $2\exp(z\sinh\eta-770\eta)/(1-e^{-\eta})$ for $z=39t$, $\cosh\eta=770/z$. An independently indexed sparse exponential checks both exposures on the first sampled character. Floating-point roundoff is separate. These are probabilities of the commissioned release.

## Does a below-breakup input contribute to reception?

On the vacant reference the independent pair plus single costs at least 104. A sharp chain of three singlet stocks on degree-five ports has eleven occupied–vacant links and two internal links. Its mean energy is $11(8+1/2)+2=95.5$. Each of the eleven vacancy hops contributes amplitude of magnitude $1/2$ to a distinct occupation, giving energy variance $11/4$. The commissioned filter uses this mean as its centre and has width one. [Independent threshold](../../particles/COLOUR_BINDING.md) · [Dressed hopping matrix](dressed_release.py)

The filter acts on the original triangular source through the dressed generator with accepted amplitude $F(E)=\exp[-(E-95.5)^2]$. The supremum of $F$ above and including 104 is $\delta=\exp(-72.25)$. Thus the entire high-energy component contaminates any one filtered receiver amplitude vector by norm at most $\delta$, for every character. The table gives **joint** probabilities per original preparation. They include the filter acceptance.

| Receiver | Filtered mean at 0 | Filtered mean at 16 | Below-104 joint at 16, lower limit | Below-104 release/hold comparison, lower limit |
|---|---:|---:|---:|---:|
| Complete | $7.20\times10^{-30}$ | $1.73\times10^{-28}$ | $8.25\times10^{-29}$ | $1.30\times10^{-29}$ |
| Triangular | $3.15\times10^{-30}$ | $8.24\times10^{-30}$ | $3.50\times10^{-30}$ | $1.85\times10^{-31}$ |

The zero-exposure control measures the receiver population introduced by the spectral preparation. For character $\theta$, write $p_0,p_{16}$ for its smooth-filter probabilities. The reverse triangle inequality bounds the below-104 filtered probability at 16 from below by $[\sqrt{p_{16}}-\delta]_+^2$. A separate balanced interferometer applies the release in one arm and holds the filtered copy in the other, then compares them on a common reference. Its difference output, restricted to the receiver and the below-104 part of the filtered input, has probability at least $[|\sqrt{p_{16}}-\sqrt{p_0}|-2\delta]_+^2/4$ at each character. The inequality holds for any common-reference arm phase. A positive integral detects a change beyond an unchanged, initially populated receiver. This is a commissioned coherent comparison.

The four below-threshold lower limits use a separate held bank of 48 independent angle vectors, with the same simultaneous 99% survival bound applied to the four nonnegative pointwise lower estimates. Each vector covers all 92 seams. The receipt gives the means, standard errors and held seed. During filter selection an exponential favouring the bottom of the spectrum gave no resolved subthreshold lower limit on the commissioning bank. The held bank was reserved for the fixed 95.5 window. [Filter and receiver records](dressed-release.json)

For the two filtered exposures a cosine expansion at 4,096 Chebyshev nodes retains terms through degree 1,450. On the Bernstein ellipse of parameter $\eta=0.23$ let $y=39\sinh\eta$. The uniform truncation and aliasing error together are bounded by $4\exp[y^2+t y-1451\eta]/(1-e^{-\eta})<10^{-44}$. The analysis subtracts the amplitude error before forming lower estimates. A separate calculation on the first held character expands the Gaussian on the squared Hamiltonian using positive modified-Bessel coefficients, then evolves that state by sparse exponentiation. The probability limits combine exact high-energy suppression and sampling uncertainty. The lower limits assume negligible numerical roundoff. A rigorous positive bound for the below-104 contribution at exposure 16 still requires an enclosure of that error. The exact order-twelve calculation above establishes a positive unfiltered arrival at exposure 1/8192. It assigns no energy band to the distinct $uud$ and $udd$ tags.

From the OPH root, run `python -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_13.dressed_release --verify`.
