# How far does a local return change the receiver's count?

**A local return changed arrivals six guide contacts away, although the earlier work-price discount vanished one contact away.** On both complete Level 3 and the bounded Level 202 mounting, the fourth receiver counted **733** payments from its guide station with the return open and **624** with it held. The first three receivers and the independently checked guide structure predict **99–120** additional fourth-receiver payments. An inverse-distance profile on equally spaced guide locations predicts **14–72** even with a fitted offset, amplitude and distance origin. [Local work measurement](../README.md) · [Receiver books, Level 3](level3.json.gz) · [Receiver books, Level 202](level202.json.gz)

### What the receivers compare

Use the original [31-station guide](../../guide_modes/README.md). Keep its −4 side neighbour active. Introduce the same 65,536 grants at +4 in both arms, in 512 batches of 128. Change only the +4 side neighbour between returning payments and holding its receipts. Each batch starts with one resident per worker and vacant exterior counters, and ends at working clearance. All working doors carry their reached settings into the next batch. Side counters distinguish incoming payers by their own receipt ports. At each cut they compare the number of payments from the guide station beside them. The dose is the number of source grants. No elapsed time or global clock enters the counts.

| Contacts from +4 | 1 | 2 | 3 | 4 (held from the prediction) | 5 | 6 | 7 | 8 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Receipts, +4 returning | 13,156 | 5,025 | 1,920 | 733 | 280 | 107 | 41 | 15 |
| Receipts, +4 held | 11,195 | 4,276 | 1,633 | 624 | 239 | 91 | 35 | 13 |
| Additional receipts | 1,961 | 749 | 287 | **109** | 41 | 16 | 6 | 2 |

These counts agree exactly on the two mountings at full dose. At half dose the first four excesses are 980, 375, 144, 55 on Level 3 and 981, 374, 143, 55 on the Level 202 patch. The observer count changes even beyond six contacts. The conservative allowance below resolves a positive underlying whole-turn response through six.

### The held prediction

Each complete turn pays a station’s three neighbours once. Let $x_i$ denote the ideal number of payments through each door after a point dose $g$; the balance equation on the strip is $Ax=g$. Here $A$ has diagonal 3, reduced by $1/3$ at each active side return, and nearest-neighbour entries $-1$. The ends have exterior neighbours and zero continuation. This equation and the actual cyclic order of the three doors were verified in the [restored guide experiment](../../guide_modes/README.md). The [reader](read.py) checks each local payer against the corresponding recipient, every working balance at every batch cut, and each door successor across batches, on the current preparations as well.

For a train that ends partway through a turn, any door count differs from the mean of its station’s three counts by at most $2/3$. The two lateral receipts give a residual in $Ax=g$ of at most $4/3$ per station. At a returner its own partial turn and the partial payment into it add at most $8/9$. Every row of $A$ has diagonal minus the sum of absolute off-diagonal entries at least $2/3$. At a coordinate maximizing the absolute deviation, these inequalities bound the deviation of the station mean from $x_i$ by $(20/9)/(2/3)=10/3$. Including the counter’s particular door gives **4 per arm, 8 per difference**. This is a deterministic end-of-train bound. The doors carry across all 512 batches, so it applies once to the cumulative reading.

At $d=1,\ldots,11$ contacts to the right of +4, both ideal profiles obey $3x_d=x_{d-1}+x_{d+1}$ with $x_{12}=0$. So does their difference. Define $F_0=0$, $F_1=1$, $F_{k+1}=3F_k-F_{k-1}$. The positive-distance difference is proportional to $F_{12-d}$. The measured third count **287**, the finite-end ratio $F_8/F_9$, and eight tickets’ allowance at each counter give **99–120** for the fourth count. This test withholds the fourth count when calculating either prediction. The earlier acquisition already existed when the two formulas were applied.

For the rival $y_d=a+b/(r_0+hd)$, let $p=y_1-y_2$, $q=y_2-y_3$, and $t=y_3-y_4$. For distinct finite readings the cross ratio is $pt/((p+q)(q+t))=1/4$, whence $t=q(p+q)/(3p-q)$. The reader encloses the possible first three readings and fourth observation, granting the rival the same eight-ticket tolerance at each. The fourth can be only **14–72**. A synthetic inverse profile 60, 30, 20, 15 gives exactly $1/4$ as a control on the discriminator. The measured four-count ratio is $8989/44640$ (0.20137).

### Scope for OW-20 and OW-31

The finite leaking guide predicts a nonzero and measurable remote capture response. The earlier scalar price experiment charged for a prescribed number of local turns. These are different operations on the same two guide mountings. This test measures a detector count, with distances counted along the enrolled guide. The comparison assumes equal increments of physical radius when interpreting the inverse-distance rival. An independently measured nonlinear map from contact number to radius could change that comparison. No independent radial ranging, charge-sensitive force, retained binding energy or optical transition is measured here. The result separates these two candidate explanations of the receiver counts on the specified guide and leaves both OpenWave rows open on those further measurements. [Measured binding in the mounted chamber](../../README.md) · [Collider replay](replay.json)

Run `python3 -IBS read.py` for all receipt and replay checks. With NumPy available, `python3 -IB acquire.py` re-executes both preparations and checks their archives.
