# A Place for Every Tree

**Curve Interpolation for VOLE-in-the-Head Signatures**

[Read the manuscript](manuscript.pdf) · [LaTeX source](manuscript.tex)

This research draft studies how the choice of interpolation curve changes the tree depths available to a VOLE-in-the-Head signature. The experiments compare a polynomial CRT baseline and curve-based profiles in FAEST AES-128 and an SDitH-based Ball9 implementation. The measured speed improvements depend on the selected tree geometry and the machine. The paper also reports the smaller effect at fixed tree depths.

## Build

Use a local pdfLaTeX installation with the Latin Modern fonts and the packages listed in the source.

~~~sh
pdflatex -halt-on-error manuscript.tex
pdflatex -halt-on-error manuscript.tex
~~~

## Verify the tables and measurements

With Python 3.10+ and NumPy installed, run the checker from this directory.

~~~sh
python check.py
~~~

The checker evaluates the multiplication identity on every binary input basis pair for each included table, checks the challenge rank and validates the exact 330-gate bound in the published local-circuit catalogue. For the genus-sixteen tables it checks the arithmetic of the archived rank intervals and their rounded lower bounds on the negative binary logarithm. It recomputes the final means and paired bootstrap intervals from the recorded nanosecond observations. Reproducing these statistics uses existing measurements. It does not time a new signature run or regenerate the rank certificates from their local blocks.

| Data | Contents |
|---|---|
| [Multiplication tables](data/tables) | Binary linear forms, tree fields, reconstruction columns and local place assignments for the genus-two example and both genus-sixteen finalists. |
| [Rank certificates](data/certificates) | Four-mask rank sum or interval, dimensions, and binding hash for the corresponding table. Binary table files must retain their original line endings for the hash check. |
| [Circuit costs](data/local-costs.csv) | All 649 degree/multiplicity pairs with total local dimension at most 129 used in the genus-two certificate. |
| [Finalists](data/winners.csv) | Selected profiles with tree depths, byte lengths, gate counts, extraction metrics and separate timing stages. |
| [FAEST observations](data/faest-timings.csv) and [SDitH observations](data/sdith-timings.csv) | The final 64 blocks of 64 inputs per profile. Timings are in nanoseconds. |
| [Fixed-forest comparisons](data/paired-tradeoffs.csv) | Timing and size comparisons at individually matched depths and opening caps, including separate polynomial kernels and control profiles. |

## Baselines

The parameter definitions and official signature sizes are taken from [FAEST v3](https://faest.info/faest-spec-v3.0.pdf) and [SDitH v3](https://www.sdith.org/docs/sdith-v3.0.pdf). The security metric certified here concerns one component of fixed-prefix extraction. The complete security reductions for the experimental profiles are outside the results established in this manuscript.
