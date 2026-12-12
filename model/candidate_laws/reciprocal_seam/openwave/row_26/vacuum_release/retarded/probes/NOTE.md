# Do two tags fall alike?

**No, for the initial release of a tag relative to its parked companions.** At 32 face pitches a lower responds 8.47 times as strongly as a colour to the same source work change. Their measured velocity responses to a kick differ by about 2%. Even with the same tag and identical recoil, a change of preparation can reverse the sign.

[Simulated means](readings.json) · [Replay](compare.py) · [Checks](test_probes.py) · [Large-distance proof](../ASYMPTOTIC.md) · [Launch and recoil](../RECOIL.md)

## Change only which member can move

Use the same four-site source in both experiments, averaging the six edges and both outside placements. The chosen contact exchanges a lower with a colour, writing four electric units. Compare the sign mean $h=-1/4$ with zero. The source work gap is $F_A/16$. The receivers prepare all six positions with equal amplitudes among upper singles. Their inventory always contains one lower and three different colours in total. The three holders at $v_i+3b_i$ for $i=0,2,4$ stay parked outside the two-hop neighbourhood.

| Moving tag | Charge $Q$ | Parked charges |
|---|---:|---|
| Lower | −3 | +1, +1, +1 |
| First colour | +1 | −3, +1, +1 |
| First colour, rotated support charges | +1 | +1, −3, +1 |

Each opening is neutral. Its charge distribution depends on which tag moves. The colour opening loses threefold symmetry, so the receivers first calibrate **all six** isolated wait phases on separate copies. The phase spread reaches 1.016 radians for the first colour setting. They apply the calibrated corrections with the source present and stop the mean launch velocity by the same independent work test as before. The calculation retains the source-dependent phases. It sums over all four source placements of the lower and averages before choosing the rest kick.

For clarity, let $X_{\sigma j}$ be the electric cross energy per step for source order $\sigma$ and tag at $j$. The code uses the coefficient $1/54$ for the cross term and $1/108$ for a self term. For a probe comparison from $i$ to $j$, put $\delta_\sigma=X_{\sigma i}-X_{\sigma j}$. At zero rate the complex visibility is the hop overlap times the mean of $\exp(iT\delta_\sigma)$ over all four orders. For its derivative only the two active orders contribute. Put

$$
 \alpha=\tfrac{s}{2}(X_{+i}+X_{+j}-X_{-i}-X_{-j}),\quad
 \beta=\tfrac{T}{2}(\delta_++\delta_-),\qquad
 x+iy=-4Q H_{uv}(T-s).
$$

The positive order has the lower or tag at the first endpoint. Per unit work gap the two signed terms in the [retarded kernel](../ASYMPTOTIC.md#1-reduce-the-two-local-records-to-a-causal-kernel) sum to $F e^{i\beta}\sin y\, [e^{-x+i\alpha}-e^{x-i\alpha}]$ per slot before the window and kick. Here $F$ is the one-hop or two-hop overlap. The sign of $Q$ enters both the electric phases and the path writes. Neutrality keeps the source detuning $O(R^{-2})$. The mean source has zero dipole in either pair of orders, so after isolated calibration the remaining probe detuning is $O(R^{-3})$. The [rest correction](../RECOIL.md#why-cancelling-velocity-preserves-the-leading-acceleration) is therefore still subleading.

## Read the acceleration and the recoil separately

Let $L$ be the one-unit squared displacement norm. The dual bonds at a corner have equal norm and their difference also has that norm, so their sum has squared norm $3L$. The two measurements use different overlaps. In the regular limit the inverse recoil $M_Q$ and inward acceleration derivative per source work gap and rate are

$$
 M_Q=\frac{e^{-Q^2L/2}}6 I,\qquad
 a_Q=\frac{16 Q^2 e^{-3Q^2L/2}\pi K^2}{128cR^2}+o(R^{-2}).
$$

With $L=0.00503581703$ on the [regular mesh](../release/NOTE.md), the lower-to-colour acceleration ratio tends to $9e^{-12L}=8.47224$. A common applied force in tag recoil units would give the mobility ratio $e^{-4L}=0.980058$. Multiplying each acceleration by its own inverse mobility gives a force ratio $9e^{-8L}=8.64463$. A common acceleration would give one.

The table gives inward derivatives in pitches per squared release exposure per source work gap and source rate. The receivers count 167 field comparisons, with the same smooth start at band scale 16 and regulator periods 512, 1024 and 2048. Each position is in the two face basis directions. The replay differentiates the stopping kick as well as the landing probabilities.

| Position | Lower | Colour | Colour, rotated | Lower / colour |
|---|---:|---:|---:|---:|
| (16, 0) | 1.34810 × 10⁻⁷ | 1.59947 × 10⁻⁸ | 1.59567 × 10⁻⁸ | 8.4284 |
| (32, 0) | 3.38522 × 10⁻⁸ | 3.99755 × 10⁻⁹ | 3.99721 × 10⁻⁹ | 8.4682 |
| (16, 16) | 4.59240 × 10⁻⁸ | 5.42537 × 10⁻⁹ | 5.42621 × 10⁻⁹ | 8.4647 |

The four work sums per axis reconstruct the projected velocity to within $10^{-15}$ of zero. Each directional mobility lies within $8\times10^{-6}$ of the predicted limiting value, 0.162932 for the lower or 0.166248 for the colour. These are checks of simulated means with the declared phase and exchange units. They carry no estimate of counting error or rigorous mesh remainder.

## An equal-recoil control

Keep the lower and its three holders. On fresh copies multiply the six amplitudes by real signs before waiting.

* Use six positive signs with probability $2/3$ or alternating signs otherwise.
* On the other bank rotate $(+,+,+,-,-,-)$ uniformly.

In both banks the mean sign product across every edge is $1/3$. This multiplies every interfering term in the one-hop work by the same factor. All other work terms see the same position probabilities. While the probe waits, each history preserves its tag position. Thus both banks have identical work at **every** kick, the same rest setting and the same positive mobility, one third of the original. The mean sign product between endpoints two steps apart is $1$ in the first bank and $-1/3$ in the second. Only these pairs enter the source-dependent landing contrast. Hence the second vector response is exactly $-1/3$ of the first, including the rest adjustment. At 16 pitches the inward reading changes from $+1.34810\times10^{-7}$ to $-4.49368\times10^{-8}$.

This excludes universal free fall **for this tag comparison** even at equal positive recoil. The companions are supported and the signal depends on the prepared exchange coherences. A freely translating neutral body, its proper clock and a preparation-independent gravitational response require separate evidence.

From RER with NumPy, SciPy and pytest installed run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.probes
python -B -m "$m.compare" --verify
python -B -m pytest -p no:cacheprovider -q model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/probes
~~~
