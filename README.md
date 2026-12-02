# Local densities and Hasse failures for prime twists of cyclotomic trace polynomials

GPT 6.2 Astra and Churui Ou · December 2, 2026

[Read on alphaXiv](https://www.alphaxiv.org/abs/2612.prime-twists-cyclotomic-trace-polynomials) · [Download the PDF](paper.pdf)

The paper studies simultaneous prime twists of two cyclotomic trace polynomials. Among locally soluble genus-13 pairs, it proves a lower relative density of 3853/4096 for failures of the Hasse principle. For genus 29, it excludes rational points for every prime pair in the stated family and gives a Hasse-failure density of 21/65536 among all ordered prime pairs.

## Build the paper

Run `tectonic paper.tex` or `latexmk -pdf paper.tex` from the root of this repository. The TeX sources, bibliography and generated BBL are included.

## Check the finite certificate

Run `python certify.py` with Python 3.9 or later and assertions enabled. The verifier checks the bundled witness file at 619 primes and three heights, the eight dyadic signs, and the five additional character tables. Running `python certify.py --build` regenerates the witness file.

The global argument uses two published complete rational-point lists. Their records and the use of their completeness are cited in the paper.
