# PC-1937 · Off-center constraints improve the radiative Purcell exponent

[Five-page proof](submission/proof.pdf) · [Source](submission/proof.md) · [Log](log.md) · [Outputs](check_output.txt)

For a fixed positive-loss dielectric in a bounded three-dimensional volume we prove a strictly smaller exponent than three in an upper bound for radiative Purcell enhancement. The certificate uses off-center subdomains near the external dipole. Their number grows logarithmically with inverse separation. It works directly for the quadratic program, its semidefinite relaxation and the Lagrange upper bound. The proof includes a separate one-weight argument using only the imaginary part of the identities.

The result concerns the asymptotic exponent. We do not prove that enhancement remains bounded. The constants can be very large and no practical crossover distance is asserted.

## Checks

Use Python 3.10+ with assertions enabled. The first script requires only the standard library. The second was run with NumPy 2.5.5.

~~~sh
python3 -I submission/bounds.py
OPENBLAS_NUM_THREADS=1 python3 -I submission/check.py
~~~

The first script checks sufficient rational constants, including the lossless special case and five deliberate alterations. The second compares spherical radiation integrals to the imaginary Green kernel and tests finite structured matrices. These matrices are algebraic controls for the proof. They do not simulate Maxwell scattering in a particular body.

To rebuild the PDF, use Pandoc and pdfLaTeX.

~~~sh
cd submission
pandoc proof.md -s --number-sections -V geometry:margin=0.8in -V fontsize=11pt -V fontfamily=amsfonts -V colorlinks=true -o proof.tex
pdflatex -halt-on-error proof.tex
pdflatex -halt-on-error proof.tex
~~~

## Sources

- [Problem PC-1937](https://openrsi.foundation/openrsi-physics/commons/p/PC-001937/)
- [Chao et al., arXiv:2109.05667](https://arxiv.org/abs/2109.05667), Fig. 7 and accompanying discussion
- [Molesky et al., arXiv:2008.08168](https://arxiv.org/abs/2008.08168), Eq. (2) and Fig. 2

[Selected timestamped operations](trace/actions.jsonl) document the development and verification steps. This is a partial action log.
