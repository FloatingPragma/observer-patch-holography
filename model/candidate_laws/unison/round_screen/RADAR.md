# What the two observers recorded

**2a and 2b.** A home asked for an echo, a second home answered a local signal, and a fifth answer disappeared when its reply was muted. The experiment distinguishes service of the requests. The same measured timings fit a six-write delay exactly. A de Sitter interpretation of the changing phase delays depends on the clocks and on identifying signal times with optical ranges.

[Pulse hand](hand.py) · [Plan and detector revision](RADAR_PLAN.md) · [First reader](radar.py) · [First records](radar.json) · [Three-pair comparison](echo.json) · [Five-pair plan](SERIES_PLAN.md) · [Sequence](series.py) · [Full records](records/series/) · [Results](series.json) · [Width and placement](WIDTH.md)

## The clock corner

Home 0 uses its first corner's closing pin f. At commit n form a weighted mean of the latest 25 readings, with weights proportional to exp(−j²/(2σ²)) for j = −12 to 12. The value is available at n, with center n−12. Multiply it by its copy from D commits earlier. Trapezoidal sums of the products give a phase. Fix its scale at the middle commit of the comparison by multiplying that product by 51/π. This supplies a calibration from the observed antipodal rate crest. It uses neither an exponential nor a desired phase profile. The first available index is D+25, and the local hand is used only where every product is positive. The delay and filter were explored on the first three histories.

Select seven equally spaced phases between commits 77 and 97 and interpolate mark indices linearly. The comparison uses two **different columns**, the uniform projections of the opening pin and the mid-step rate. They are dynamically correlated with the closing pin. They require receipt of the other homes' records. For their two-vector uᵢ at each mark take

    Wᵢⱼ = det(uᵢ,uⱼ),        C = W₀₁W₂₃/(W₀₂W₁₃).

For an undisturbed uniform oscillator, these two columns are a fixed linear transformation of sine and cosine at half the optical angular frequency. Thus Wᵢⱼ is proportional to the sine of the half-angle difference. The ratio cancels any fixed invertible choice of the two axes and any joint multiplicative gain per mark. It implements the [four-mark test](CLOCK_LIMIT.md) in the ideal model. Noisy interpolation need not preserve it.

| Four marks using every second phase | 1804 | 2804 | 3804 |
| --- | ---: | ---: | ---: |
| Width 4, D=51 | 0.24120 | 0.24042 | 0.24137 |
| Width 3.5 | 0.24644 | 0.24534 | 0.24665 |
| Width 3 | 0.25213 | 0.25070 | 0.25233 |
| Width 4, D=41 | 0.24982 | 0.25233 | 0.25150 |
| Equal native counts | 0.26116 | 0.26096 | 0.26070 |

The width-4 de Sitter prediction is about 0.239, the affine flat reading 0.250. Width 3 crosses the latter. The [stored comparisons](hand.json) retain the four shorter spacings, their doubled predictions and D=54 on a shorter interval. No selection by this statistic alone is robust. The [separate signs](STANDARD.md) support ordinary phase timing over the multiplicative clock if the private hand is the standard.

## The two other corners

The pulse source is corner 0. The other two corners of its home, 166 and 163, receive opposite impulses for a probe. Home 15 reads the rate difference on 415 and 408 and, after the first magnitude ≥256, sends opposite impulses on its own pair at its next opening. Its two impulses have magnitude 2²⁰ each. The outgoing probe has magnitude 2¹⁴ per corner. The sender reads its rate difference, with a threshold of 49,152. A send after commit n is a drive in write n+1. The scheduled controller sees no distance, private oscillator variables or predicted return. Reflection interchanges the two members of each pair while fixing corner 0. Its antisymmetric response vanishes at 0 and in the uniform projection. This separates the local clock signal from the radar signal in this ideal linear instrument.

On 1804, 4804 and 5804 the differences in the clock corner and the two uniform projections between matched variants and the corresponding silent records stayed below 2×10⁻¹⁰. The previous return threshold 32,768 produced false detections even in disabled cases on 4804 and 5804. With the revised detector, the nine individually launched probes all arrived three writes later and returned after six. Every matched disabled control missed the return. These are paired simulations using common random inputs. The [first data file](radar.json) retains both receipts, the three clock columns and two rate differences used by the comparison, plus the drives. It can be rebuilt from the complete settlements.

## Five replies in one history

Use a fresh sequence on the known 4804 path. Commit the unlaunched first 96 active writes. Apply the clock impulse at the next opening. Each differential detector subtracts the post-hit tail from the corresponding 1804 pilot after **its own** first and subsequent hits. It never subtracts a template before the hit. The finite response recording is supplied apparatus. The five absolute local versions are as follows.

| Probe | Sent after | Seen by 15 | Reply drive | Seen by 0 | If reply five is muted |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 173 | 176 | 177 | 179 | 179 |
| 2 | 177 | 180 | 181 | 183 | 183 |
| 3 | 181 | 184 | 185 | 187 | 187 |
| 4 | 185 | 188 | 189 | 191 | 191 |
| 5 | 189 | 192 | 193 | 195 | Missing |

The muted receiver still attempts to subtract the learned reply. Its three extra threshold crossings at 193–195 are spurious. The [long repeats](QUIET.md) expose further false alarms once the calibration ends. The detector is usable on the reported active sequence with explicit scope. The repair law places no silence condition on the oscillators.

On the calibrated dimensionless phase φ, let y = exp φ. Fit y′−y = B₀ + B₁ y′y on trips 1 and 3 with positive B₀,B₁. Predict the other returns from their emissions by y′ = (y+B₀)/(1−B₁y). Compare a constant return increment fitted by its mean and an affine map in φ using the same two training pairs. This is retrospective evaluation with held pairs. Trip 2 interpolates, trips 4 and 5 extrapolate. The Gaussian width-4 hand uses the middle rate at relative age 87 to set its scale.

| Clock and prediction | Signed phase error on trip 2 | Trip 4 | Trip 5 |
| --- | ---: | ---: | ---: |
| Local product, de Sitter | −0.00122 | +0.00843 | −0.00626 |
| Local product, constant | +0.01310 | +0.03324 | −0.01160 |
| Local product, affine | +0.01106 | −0.02519 | −0.09686 |
| Width 3, de Sitter | −0.00067 | +0.02913 | +0.02789 |
| Uniform mode log ratio, de Sitter | +0.00023 | +0.00106 | Missing |
| Supplementary endpoint ratio, de Sitter | +0.00125 | −0.00035 | −0.00258 |
| Native count, constant | 0 | 0 | 0 |

The adjacent-rate ratio lacks count 196 because settlement ended. The [supplementary endpoint reader](WIDTH.md) was added after that finding. No extra post-stop field sample is allowed. The same file tests an unlocated timer and independent angular placement. Both comparisons prevent treating small phase residuals as physical curvature. The fifth echo is a measured event in a versioned record. Whether this event determines a null round trip between freely carried clocks remains open.
