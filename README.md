# From curvature at one scale to full curvature

Willy Nilsson · December 2026

[Read the paper](paper.pdf) · [LaTeX source](paper.tex) · [Bibliography](references.bib)

A single gap in Pisier’s matrix modulus gives full curvature in every equivalent uniformly convex norm. The paper also estimates the gap near one using Markov type or a dual renorming, with convexity powers at least two. The exponent is sharp for a fixed norm. A separate section computes the small-scale modulus on the tree spaces of [Different critical exponents for Markov type and martingale type, v2](https://certxiv.org/abs/certxiv:2612.00213v2).

## Correction to Theorem 5

[Version 1](https://certxiv.org/abs/certxiv:2612.00218v1) omitted q ≥ 2 from the Markov-type bound. The closed-ball convention gives δ(d) = d/2 on the real line. With p = 2 and q = 3/2, the predicted lower bound with exponent 3/4 is false because the exact gap is 1 − t. Every norm in real dimension at least two forces q ≥ 2. A short proof follows Theorem 5. Theorem 1 and the sharpness examples are unchanged.

The theorem gives the estimate directly in the curved norm A when A itself has the required convexity power. If only an equivalent norm has it, the conclusion concerns a norm N arbitrarily close to A.

## Scope of verification

The proof of the tree profile is independent of the probabilistic result in the earlier paper. The statements identifying its Markov constants and the type endpoints use that result. The full formula for arbitrary lists repeats each block in the ℓp sum. The paper gives a counterexample to dropping that condition when p < 2, and explains the special case of the regular consecutive heights.

| File | Finite checks |
| --- | --- |
| `verify.py` | Rational vector-valued dilation, powers and a max-norm witness |
| `verify_scalar.py` | Floating-point scalar and conjugate-dual calculations, exact row signs |
| `verify_cube.py` | Exact signed-cube spectrum and numerical deficit and convexity probes |
| `verify_line.py` | Exact real-line obstruction, spectral inequality and exponent checks |
| `verify_walk.py` | Rational complex phases, dummy edges, reversibility and conditional means |
| `verify_tree.py` | Exact projections, Haar tests and block counts, numerical path approximations |

These computations test finite identities and conventions. The uniform estimates, geometry of renorming and infinite-dimensional applications are written proofs.

## Finite checks

Run each program from the repository root with Python 3.12. All use the standard library and require no network. Run with assertions enabled.

```sh
python3.12 -IB verify.py
python3.12 -IB verify_cube.py
python3.12 -IB verify_scalar.py
python3.12 -IB verify_tree.py
python3.12 -IB verify_line.py
python3.12 -IB verify_walk.py
```

## Typesetting

The bibliography is embedded in the manuscript. The separate BibTeX file is for reference checking. With a current TeX Live installation, use

```sh
for pass in 1 2 3
do
  pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error paper.tex || exit 1
done
```

OpenAI ChatGPT and Codex provided substantial assistance with mathematics, writing, review and verification. The author is responsible for the article. The project makes no claim of historical priority.
