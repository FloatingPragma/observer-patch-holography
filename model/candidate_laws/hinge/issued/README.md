# The four issued Hinge histories

A hub can recover the command, trial boundary and reply from its own shared writes. On this menu, four successive headers suffice even when the first participant is a helper the other hub never meets. A single header can name three different operations. Port 5 from hub 0 can copy Y from home 6, Y from home 4 or hub 0’s own Y on its link to home 4.

The [unaltered archive](signed_20.json.gz) contains both preparations, 321 and 881, each with its signed run and alternative response control. The [receipt](receipt.json) and [verifier](verify.py) tie the public [T record](../records/t_questions.json), [opening words](../records/reference_20.json) and [signed service](../signed_service.py) to those same histories. This is a replay of Hinge, a research candidate. The final repair law remains open.

| Quantity per history | Exact count |
|---|---:|
| Paired posts | 270,557 |
| Opening, including eight ordinary triplets | 4,061 |
| Signed requests in 384 blocks | 196,608 |
| Extra posts to copy helper replies | 69,888 |
| Trial resets | 21,504 |
| Total writes at hub 0 | 223,151 |
| Total writes at hub 1 | 240,815 |

The SHA-256 of the gzip file is `e9884af894caafd9c1e2b666f4f448e0d20d18c2ad4a94a6e8d8ef9bc8e26117`. The expanded bytes have SHA-256 `b3efb4327560bc85510ca506ca1e7c073740f22f8bcc2d1736d9e0156dc6ff7c`. In each `cases[name]`, `prefix` counts opening posts and `pages` indexes the shared `entries` dictionary. An entry contains a directed corner pair, the ordered authors, their physical gateways, two local charts, two local meter words and the published decoded label. Each appearance of a dictionary index is a new post. A home keeps the subsequence containing its own address. Its one-based write index gives a local ordering. No conversion to elapsed time is assumed.

## 1 · Delivery and settlement

[Opening replay](opening.py) builds the 60 directed links and 12 circuits from the [native atlas](../../fold/screen.py). Home labels here are the archive's. Use `home_of_screen` in the opening record to convert from Hinge screen indices. The five active cells 0, 1, 2, 3 and 5 correspond to archive homes 0, 1, 6, 5 and 4.

The original preparation uses Python `Random(seed)` for the 30 signs in increasing order of native address pairs. The breadth-first corner tree starts at native corner 0. Each nonroot corner writes a reversal or a confirmation after its first circuit. Only a reversal adds to the two initial write counts. A final positive circuit at every corner closes the repair. That gives 30 initial writes, 120 circuit reports and 11 decisions. The following 60 directed markers bring the total to 221.

Each home starts with its count on all three lanes. For incident arrivals $x_k$ and settled sign $s_{ij}$, the return to neighbour $j$ carries $s_{ij}(2\sum_k x_k - 3x_j)$. The eight returns per lane use six signed base-12 digits per integer. Before the fifth return from $i$ to $j$, forward early arrivals at $i$ from its least neighbour other than $j$. Copy four when $i$ is the least neighbour of $j$, two otherwise. The 480 ordinary words and 160 forwarded words account for the remaining 3,840 posts. The verifier checks the full opening including all copies and reproduces the deposited counts and ordinary words independently of the stored prefix. Current larger-screen preparations can use a different seed convention.

## 2a and 2b · What each hub reads

Each hub counts six incident port-9 markers, then skips 144 common digit posts on the 0–1 link. Both directions carry eight ordinary and four forwarded words. On the issued runs the first shared signed report is write 432 at each hub. The decoder uses neither a simulator block number nor a trial label. It keeps the direction and port of each shared header, plus the earlier three such headers when present. A sharp X, Y or Z uses port 0, 1 or 2. A facing comparison uses port 3. For a helper contact, the participating hub immediately posts the same sign to its peer on the original port plus four. A copy carries the original reply and advances the receiving book once. There is no extra draw.

**Finite decoding proof.** The four timing phases in [`block`](../signed_service.py) give 80 distinct trial sequences. Each has at least eight commands. Thus a four-header window intersects at most two trials. [`trailing_window`](../signed_service.py) enumerates every such window, including the initial shorter ones and every allowed pair of adjacent trials. On every repeated key it checks equality of the entire request including its reset flag. Induction over common posts gives the same reconstructed commands and signs at both hubs. The verifier compares these with each scheduled request and checks the original side post and every copy. The two extra local write counts differ because 26,112 side posts involve hub 0 and 43,776 involve hub 1.

Three headers alone fail. Three consecutive ports 5, 7 and 6 from hub 0 to hub 1 end with a Z check from helper 6 in D, or from helper 4 in F. The preceding header distinguishes the cases. It is port 1 from hub 1 in D and port 3 from hub 0 in F. The [tests](test_issued.py) exercise that collision. The code recovers **completed** requests on this menu. It leaves the choice of the next request to the supplied schedule.

In the first forward U.XX trial the first helper appears at logical check 147. Native home 5 and hub 1 write port 1 on their respective writes 419 and 578. Hub 1 copies the sign to hub 0 on port 5 at writes 579 and 578 respectively. The signed readings are −1 in 321 and +1 in 881. These posts occupy archive positions 4,208 and 4,209. The tests change the first helper sign and require rejection.

The signed replay checks every conditional probability and update with [the integer rule](../memory.py). [The control calibration](control.json) stores the competing branch's probability of a positive reply as a function of the nonnegative count ratio, separately for sharp and facing queries. Negating the ratio complements the probability. The verifier independently solves the [order equations](../selection/PROOF.md) on the rival root $(-1,0)$ and checks the full calibration. Both modes apply the same count update. They use Python random streams starting at 360034 plus the preparation seed, plus one for a control. A reduced probability $a/b$ accepts a positive sign for draws below $a$ in `range(b)`, consuming no draw when $b=1$. These are seeded replays. The schedules, comparison memory and source of randomness are supplied. The [selection proof](../selection/PROOF.md) states the extra premises used to choose between these responses. Agreement of the records alone proves neither an autonomous choice of questions nor operational isolation of the two hubs.

### What the copy predicts for hub 0

The [helper comparison](helper.py) uses every U trial in which hub 0 asks X first. It reads the first six signs and the current question, with no restriction on the answer or the later setting. Call the earlier signs $a,b,c,d,e,f$ in their local order on the shared link. The first helper's Y reply is $c$. Hub 0 learns it on the copy. For all 64 prefixes the integer rule gives each of the first six signs conditional probability one half. For the seventh sign $w$ it gives

$$
\Pr(w=+1\mid a,b,c,d,e,f)=\frac{25+16bcdef}{50}.
$$

The verifier checks every branch exactly. In 321/signed the first and thirteenth qualifying prefixes are $(+,-,-,+,+,+)$ and $(+,-,+,+,+,+)$. Their probabilities are 41/50 and 9/50. Erasing $c$ makes these six-sign preparations indistinguishable to a reader using just the remaining signs. With fresh draws and no other source of $c$, averaging over the missing sign gives one half. This argument does not apply to a reader supplied the replay seed.

Both hubs separately predict $w=bcdef$ on the same [issued comparisons](helper.json). In the signed histories this succeeds 943/1,152 and 949/1,152 times, combined **1,892/2,304** against the prediction 41/50. On the same questions in the competing controls it succeeds 583/1,152 and 584/1,152 times, combined **1,167/2,304** against one half. Under independent draws the model standard deviations of the two combined counts are 18.4 and 24 respectively. These are retrospective comparisons with two seeded records per response. The hubs see the same events, so each comparison counts once. The copy is an explicit communication channel.

## A1 and A2 · Complete actuator and measured replies

[The meter](actuator.py) uses the installed [Fold actuator](../../fold/instrument.py), with the Hinge mounting. Write $B$ for the two 13-component columns. Column one has a uniform $1/\sqrt{24}$ on the twelve ports. On the oriented five-port ring about zero, add the two components of the unit circle harmonic divided by $\sqrt5$ to the respective columns. Column two has $1/\sqrt2$ in slot 12. For a signed axis command set $X=\exp(s(P-\varphi)D_p)B$. The instrument rounds the thirteen entries of $4096XX^T e_{12}$. The two books keep those integers in their own charts. The verifier decodes each independently before reading the published label, checks the native gateway and both proper turns, and repeats the local pulse and column transport for all 1,207 distinct entries. Every history uses all 24 codes and every home encounters all twelve axes.

The direct sum of two copies of the installed response preserves linear independence, brackets and conjugation. The [Fold proof](../../fold/GAUGE.md) and its checker give dimension twelve, centre dimension one, closure on all 144 ordered pairs and the 60 inner turns. Equivariance carries the common calibration to each proper chart. The Hinge checker additionally encloses all 312 correlation bins with 160-bit ball arithmetic. The smallest certified distance to a rounding boundary exceeds 0.00363388 gain units. At $P=\varphi$ every axis returns the blank word. The complete response belongs to the declared actuator. The numerical rank of the unrounded correlation slopes at this one mounting is eight at tolerance $10^{-9}$.

**Why the receipts alone cannot establish closure.** The [control](counterexample.py) changes the actuator independently of the archived lottery control. Let $u$ have ones on the twelve ports and zero in the last slot, $W=e_{12}$ and $w_i=e_i+e_{\bar i}-u/6$, where the bar denotes the opposite port. Set

$$
D'_i=D_i+2^{-16}(Ww_i^T-w_iW^T).
$$

The perturbations transform with the proper turns and cancel on every opposed pair. The same inner turns survive. The angular block is unchanged, its kernel is the uniform drive, and the uniform generator $Z$ keeps its nonzero scalar coupling. Every $D'_i u$ lies on the line of $W$. Yet $[Z,D'_i]u=144\,2^{-16}w_i$ is nonzero and angular, so this bracket lies outside the span.

The integral bound for exponentials of skew generators gives a displacement at most $2\cdot4096\cdot0.013\cdot1.3/65536$ in the meter. Here $\|w_i\|=\sqrt{5/3}<1.3$, both columns are orthonormal, and the factor two accounts for both factors of the Gram matrix. The bound is below the certified margin. Thus every signed axis bin in every chart survives the change. An **additional numerical actuator comparison** distinguishes this pair. Drive $w_0$ and its negative for hold 16 and read slot zero. Fold gives 0 and 0. The perturbed response gives −1 and +1. Neither extra exposure occurred in the histories.

## Reproduce from the repository root

Use the repository Python environment with NumPy, SciPy, python-flint and pytest.

```sh
python -m pytest -q model/candidate_laws/hinge/issued
python -m model.candidate_laws.hinge.issued.verify
python -m model.candidate_laws.hinge.issued.helper
python -m model.candidate_laws.hinge.issued.verify --service
```

The tests include a complete meter check, damaged-word controls, both openings and the first block of every case. The second command verifies the full archive and emits the receipt. Its memoization reuses exact integer operations only for identical input counts, command and sign. Every occurrence is checked. The third command reproduces the helper comparison. The last command also regenerates every signed post and all five journals on each positive run with the unmodified two-book service, without feeding it any archived replies.
