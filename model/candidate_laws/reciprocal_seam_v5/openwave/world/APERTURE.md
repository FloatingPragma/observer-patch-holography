# Two boundary readings predict the withheld contact

**2a · Observer measurement.** Inside either seven-home region, count how
many singles the inside endpoints report **entering** a boundary contact.
This count predicts whether a different contact, wholly inside, admits
two single stocks. Neither its outcome nor any entropy enters the count.

[Replay](aperture.py) · [Counts](aperture.json) · [Controls](test_aperture.py)
· [Registered opening](ELIGIBILITY.md)

Use the same 15 homes, zero initial fields and 16-contact sharp primary
preparation. Add 1,597,150,000 to the names. Use the guard $E_4=+3$
at 790. It passes on 4,096 of 16,384 units of exact probability.
Contacts are numbered from zero. Each endpoint reads its own ordered
service list. Match reports on the same attempt. The survey includes
only the contacts of this opening. The two regions were chosen after
inspecting the registration. Withholding is an inference check. For
7 the boundary includes later reports, so this cannot signal to 7.

## 1 · The common constraint

Both regions contain 785, 796, 1106, 1107, 1105 and 1104. Each also
contains one seventh home. Each set is connected.

| Seventh home | Withhold | Crossing contact and inside reporter |
|---|---|---|
| 787 | 7 | 8 at 1106, 11 at 796 |
| 790 | 11 | 4 at 790, 7 at 785, 8 at 1106 |

Homes 785, 796 and 1106 start with two doubles and one single.
Contacts 5 and 6 can move the single while preserving this count.
Their next services are respectively 7, 11 and 8. Thus exactly one of
the three incoming reports is single. Their partners at 7 and 11
are single under the guard. The inside report at 4 is always double.

Write $I_k=1$ if both entrants at $k$ are single. The boundary count
$A_k$ is therefore **$1-I_k$ on every guarded history**. All 448 public
histories pass. Shot zero gives $(A_7,A_{11})=(1,1)$. No pulse, gain
fit or private placement bit is used. The outside counts are constant
1 and 2 respectively, so counting both sides adds a fixed offset.

## 2b · What follows for a proposed area?

The [local comparisons](local_exchange.py) distinguish unequal loads
with or without transfer and the two-single outcome. All eight possible
joint results have equal probability. The number $d_k$ of compatible
opposite reports is 3, 3 or 2. Thus $\log d_k=\log2+A_k\log(3/2)$.
For any reweighting of the guarded histories, let $r$ be the marginal
of the withheld comparison and $q=(3/8,3/8,1/4)$. The
[entropy remainder](LocalExchange.lean) becomes

$$
 H(r)+\log(3/2)\,\mathbb E A_k=\log4-D(r\Vert q).
$$

The left side is stationary at the native frequencies. This is a
consequence for **one local register**, without replacing it by the
full regional entropy. Seven homes fix a count. Proper volume, area,
a universal area unit and a gravitational response remain unmeasured.

**A control on spatial weights.** For any fixed additive weights per
inside single, stationarity on all guarded transfers forces equal
weights at 7, 8 and 11, in units of $\log(3/2)$ after the common gain.
Indeed take just $E_4=3,E_{10}=4,E_{14}=3$, all others zero. There
are three public alternatives of weight 16 each before normalization,
placing the single at 7, 8 or 11. Moving between the two alternatives
that leave a given withheld report unchanged forces its two other
weights equal. Moving to the available outcome fixes the gain.
Every purely signed-field reader misses this variation. Squared
Euclidean lengths of the three links in the [receipt charts](frames.py)
give (12,4,8) or (17,5,13) for every receiver. Neither choice, nor
any strictly monotone function of these lengths, supplies the weights.

**Why timing matters.** An alternative uses terminal loads only. Let
$T$ indicate two terminal singles on 8 and $N$ count boundary contacts
with two terminal singles. Score $TN$, including zeros. Within each
joint result, $\mathbb E[T]=(2-I_7-I_{11})/4$ by exact replay. Thus
$4\mathbb E[TN]=1+\mathbb E[A_k]$ if the native conditional mixtures
are retained. Equivalently, four exposures to $T$ and one to
the other cut’s two-single bit have mean total $1+\mathbb E[A_k]$.
The gate or exposure ratio is supplied. Both fail for finer changes.
In the three alternatives above choose the single at 8. Move the
+4 reading from 10 to 12 and keep both withheld outcomes unequal
without transfer. The primary electric cost remains $34/18$ while
$T$ changes from one to zero. The incoming comparison still holds.

From RER run `python -B -m model.candidate_laws.reciprocal_seam_v5.openwave.world.aperture`.
Job 20261216-v5-r13952-02, seed 2026120202, shot zero,
[manifest](../../cloud/receipts/level202-r13952/manifest.json) SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
Only the registered shot is archived. The alternatives are v5 predictions.
