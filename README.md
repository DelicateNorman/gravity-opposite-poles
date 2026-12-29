# Maximum gravity at two opposite poles

[18-page note](proof.pdf) · [Text](proof.md) · [Checks and scope](audit.md)

Section 6 states the open question on uniqueness and the number of affine portions in the optimal radius profile. Sections 1–5 solve the equal-weight problem and the maximum of the smaller component. Sections 6–7 treat large volumes and the thin-body limit at arbitrary positive weights.

## Reproduce the checks

The computations used Python 3.12.3, SymPy 1.14.0, SciPy 1.18.1, NumPy 2.5.5, mpmath 1.3.0 and Matplotlib 3.11.2. The first two scripts require only SymPy in addition to Python.

~~~sh
python -B verify.py
python -B independent.py
python -B examples.py
python -B tilt.py
python -B weighted.py
python -B figure.py
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
~~~

- [verify.py](verify.py) recomputes the [coefficient tables](curvature.json) for the curvature lemma. Row j contains the coefficients of the j-th power of v in ascending powers of w in Section 4. The script rejects four altered copies. [Exact results](verified.txt).
- [independent.py](independent.py) differentiates the kernel in a second coordinate system, checks two regions of the curvature calculation and prints the derivative polynomial of Section 3. [Results](independent.txt).
- [examples.py](examples.py) integrates the eight profiles in [examples.txt](examples.txt) and checks 336 slope comparisons. Its variable P is the parameter of (1).
- [tilt.py](tilt.py) directly differentiates the radial integrand and tests both signs of the slope. [Review](tilt.md) and [numerical results](tilt.txt).
- [weighted.py](weighted.py) checks the weighted level curvature algebra and evaluates the affine trials by a closed antiderivative and by quadrature. [Results](weighted.txt).

[figure.py](figure.py) renders the [meridional profiles](profiles.pdf) on the opening page from the same equations used in the volume quadratures.

The [development excerpts](development.jsonl) include exploratory calculations, including pointwise tangents that were superseded by the integrated argument. Use the final note and the complete scripts for reproduction.
