# Can observers check the preparation without assuming independent writers?

**2a and 2b · Yes, for the [four facing pairs](README.md) with the same nine binary instructions.** Let a second laboratory choose any joint frequencies for those instructions, even with correlated orders. Give it the same contacts and writing operations. Use fresh draws from one stable distribution per preparation, independent of the later choice of question. Give observers the same [access to one group](PROOF.md). What can they establish from their own records?

| Preparation to be matched | Fewest fixed settings | What exact agreement implies |
|---|---:|---|
| Either sign of Z, L, R, M or N | 7 per preparation | All 512 instruction weights, including the zeros, hence the other 101 record distributions |
| Either sign of the additional phase test T | 22 per preparation | The other 86 distributions and every permitted adaptive prediction. Two distinct sources still fit. |

A setting gives the **whole distribution of six recorded bits** over fresh trials. The letter names the group whose three writers show their first two entries. Record which came first, issue or receipt. The three digits select U, V or V′ (0, 1, 2) at the other groups in alphabetical order. Each outlet reads its first receipt. For example D020 opens D and takes U at A, turned V at B and U at C. These are local comparisons with later pooling.

This is a finite implication using the [192 archived releases](books.json.gz) and their verified local responses. The reference frequencies come from an enumerated preparation. These are predictions across settings on that census. We have yet to find a freely operating source that meets them. The minima count fixed choices from the 108 possible settings. They say nothing about sample size or more general experimental designs.

## Seven settings for a sharp answer

Use **D000 D100 D010 D110 D020 D210 D111**. This is a stronger experiment than the [seven scalar contrasts](CALIBRATION.md). No independence of the extra orders from the old instructions is assumed.

Write $x=(v,f,r,p,q)$ for the input to [the device](device.py), three bits each in $v,f$ and one in each remaining slot. Let $z$ be the parity of $f$, and $\chi_s(v)=(-1)^{s\cdot v}$ with binary dot product. By [combining the six signs](PROOF.md#why-just-one-product-remains), the seven settings give $(-1)^z\chi_s(v)$ for $s=0,1,2,3,4,5,7$ respectively. The sharp settings have indices $a=0,1,2,4,7$.

1. Agreement at the certain setting forces $(-1)^z=\pm\chi_a(v)$ on every ticket of positive weight. Thus we know all eight means of $\chi_t(v)$ except $t=6\mathbin{\mathrm{xor}}a$. Inverting the sign table leaves one possible change to the reference masses, a multiple of that missing sign pattern. It has both signs among the zero masses at $v=0,3,4$. Nonnegativity forces the change to vanish.
2. D alone gives $(r,r\oplus p,r\oplus q)$. For each of its eight answers there remain five possible splits and four orientations of $f$ for each. Form one column per possibility. For each of the seven settings place a 1 at the observed three-bit answer among eight rows, with zeros elsewhere. The resulting 56 by 20 matrix has rank 20 even modulo three for every pole and every D answer. Its columns are therefore independent over the reals. The observed counts fix every weight. This also tests all correlations with D.

**Why six fail.** Keep the orientations uniform at each $(v,z)$ and cross with all eight extra orders. Then each six-bit distribution depends on just one mean of $(-1)^z\chi_s(v)$. Any six omit at least two indices $h,k$. In the frame where the requested sharp sign is positive, the original signed masses are the ordinary split probabilities. Add a small multiple of $b\chi_{h\mathbin{\mathrm{xor}}a}+c\chi_{k\mathbin{\mathrm{xor}}a}$. The [checker](panels.py) finds nonzero changes with $b,c$ in $\{0,1,-1\}$ for every omitted pair and every pole, keeping the sum of absolute masses at most one. Realize each new signed mass by its magnitude at the indicated sign. Divide any leftover weight equally between opposite signs at the same split. Orthogonality leaves every tested record distribution unchanged and changes a missing one.

## The additional phase test

For T the same seven fail. On positive T a second source passes them all yet changes the positive fraction at setting D011 from **9/16 to 10/16**. Here is a list that suffices even for arbitrary input frequencies.

~~~text
A000 A002 A020 A210 A211 B001 B200 B222 C010 C011 C100 C202 C220
D001 D012 D021 D102 D111 D202 D210 D211 D222
~~~

Each of the 64 sign products of a six-bit reading is a sign product $\chi_h(x)$ of the nine inputs. Its mean is obtained by summing signed frequencies. Across all 108 choices there are **442 distinct products**, including the constant. The list above covers all 442. Invert the 64 means for each withheld setting to obtain its entire distribution. Every permitted adaptive record is a sum of disjoint branches of such readings by the [access proof](PROOF.md#bound-what-reaches-the-exterior).

**Why every product matters.** Write $d=(0,2,5,0,0,-4,-1,2)$ in split order. The signed split masses of positive T are $d/16$. Give each nine-bit input weight

$$
\frac{1+8\max(0,(-1)^z d_v)}{4096}.
$$

Negate $d$ for the other pole. All weights are positive. The two orientations at each split together include a uniform contribution of total mass $1/8$ over the source. This gives exactly the same signed masses, with all other orders conditionally uniform. The checker verifies all 108 distributions against the original sparse census. The two sources are physically equivalent for these comparisons.

If a list misses an accessible nonconstant product, add $\chi_h(x)/4096$ to each weight. Normalization and nonnegativity survive. Only that product mean changes, by $1/8$. The seven-setting control above uses $h=62$ with $v$ in the low three bits, then $f,r,p,q$. To certify the minimum, [the script](panels.py) gives 21 products such that every setting covers exactly one of them. A list of 21 must take one setting for each. Branch on an uncovered product with fewest choices, removing the alternatives for the same member of the 21 after each choice. All branches fail in 227 search nodes.

**Finite precision.** If two sources differ by at most $\delta$ in total variation at each of the 22 settings, each accessible product mean differs by at most $2\delta$. For any fixed withheld setting, orthogonality and Cauchy–Schwarz bound total variation by $\sqrt{63}\,\delta$ from its 63 nonconstant products. The exact sharp recovery above assumes exact frequencies.

Run `python3 -IBS panels.py` here. It reads the signed local books, checks the linear response on every instruction, verifies both minima and compares the predictions with the reference census.
