# If 31 kept the clock reports

**2a · Retrospective audit of [the two-unit comparison](BLIND.md).** At
setting 3, observer 31's signed journal gives **½** success on the two
balanced ensembles. Saving a clock comparison during the trial would
raise this to **¾**. At 0 even the recorded clock comparison leaves the
operator blind to the appointments at either setting.

[Observer 9](RELAY.md) can put this same channel to use.

## What is retained?

On this opening 0 and 11 are the designated readers. Each records the
latest credit of the other known at each receipt. Every worker relays
the latest pair it knows, taking each maximum independently. At 31 the
pair is updated locally, but the ordinary journal saves no series of
those pairs. Inspecting a completed intake in a paused run verifies the
comparison available there. A later local reading would require retaining
it. Collaborators with the signed books can reconstruct it by matching
each receipt to its issue and following earlier local entries.
[Delivery rule](../../../../../service.c#L47-L56) · [Journal fields](../../../../../engine.py#L333-L344)

## The first comparison at 31

The entries are known credits of (0, 11) at 31's sixth and seventh new
receipts. Both end intakes. The arms give 34's appointment first.

| Arms | Setting 2, sixth → seventh | Setting 3, sixth → seventh |
|---|---|---|
| Early, early | (104,100) → (108,106) | (103,100) → (108,106) |
| Early, late | (104,101) → (105,103) | (104,101) → (105,102) |
| Late, early | (104,100) → (108,105) | (104,101) → (104,102) |
| Late, late | (104,101) → (108,105) | (104,101) → (104,102) |

At setting 2 the two samples identify all four inputs. At setting 3
the last two rows remain indistinguishable even with all completed
intake samples and signed postings through both closing payments. One
guess on this tie must fail. At first clearance the current pair at 31
is (114,111) on all eight choices. After closure it is (125,123).
Both priorities agree. In round two the table and endpoints shift by
24 in each component for every preceding choice. Compare second rounds
at fixed first round.

The instrument matters at the sources too. At setting 2, 37's fourth
receipt gives 11's mark **106** for early at 34 and **105** for late.
Its own signed record and grants identify only its own choice. The
single-side statement is specific to those records.

Run `python3 -IBS fronts.py` for all 128 ordered pairs including both
priorities. With native dependencies, `python3 -IB fronts.py --native`
also pauses both traversals on each same-choice repeat, verifies intake
samples at six workers against the running service, checks the journal
fields of 0, 11 and 31, and compares all signed pages with the
[uninterrupted archive](blind.json.gz).
