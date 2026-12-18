# Reverse Engineering Reality

*An Observer-First Theory of Everything.*

Forty chapters, a prologue, an epilogue and four appendices, in 47 files.

## Reading order

The two-digit filename prefix is the reading order and the only ordering rule. Sorting
`*.md` by name gives front matter, prologue, chapters 1 to 40, epilogue, appendices A to
D. `tools/build_book_pdf.py` does exactly that and rejects a file with no prefix or a
duplicated one.

The ten parts are a property of the chapter ranges rather than of the directory:

| Part | Chapters | Title |
|---|---|---|
| One | 1 to 6 | The Only Place to Stand |
| Two | 7 to 12 | The Protocol |
| Three | 13 to 16 | The Machine |
| Four | 17 to 22 | What an Observer Finds |
| Five | 23 to 25 | Why Gravity Is Different |
| Six | 26 to 28 | The Parts List |
| Seven | 29 to 30 | The Numbers and the One Line |
| Eight | 31 to 34 | Coming Back Down |
| Nine | 35 to 36 | The Loop Closes |
| Ten | 37 to 40 | Being One of These |

## Building

    python3 tools/build_book_pdf.py

Produces `book/reverse-engineering-reality-book.pdf` on a 6x9 trade trim through pandoc
and tectonic.

## Conventions

Paragraphs are single lines in the source, separated by blank lines, and wrapping is left
to the renderer. Straight quotes, American spelling. Bold marks a key term at first use
and is not used for emphasis. There are no em-dashes anywhere, by rule.


## Where the claims come from

The book tells the story of one law, [the Unison Arc law](../model/candidate_laws/unison/round_screen/README.md),
the reference law of the model and the reference member of the Unison family of repair laws, the leading
candidate family. Other laws are under investigation. Chapter 10 follows one pass and one
journal on a sphere of 1,280 homes. Chapters 15 to 17 show how an observer turns the records on its patch
of the surface into a ball of space, and the later chapters report what such observers record about order,
fields, clocks and range, and which readings of gravity, charge and particles the records leave open. The
[Collider](https://ldc.floatingpragma.ai/) is the simulator of the Unison Arc law.

The papers keep apart what is proved, what is computed and what its makers supply. The law's
[premises](../model/candidate_laws/unison/round_screen/README.md#what-the-premises-support) say what each
result rests on, and the [basis](../docs/BASIS.md#open-premises) lists the premises that wait on a measurement. Statements about experience and ethics rest on further steps named in the last chapters.

[Chapter 29](30-chapter-29.md#counting-the-sphere-from-inside) explains why the sphere has 202 splits:
the band of galaxy distances and stellar ages that admits only that level, and what is measured first.

[Appendix D](46-appendix-d.md) explains how to repeat the checks.
