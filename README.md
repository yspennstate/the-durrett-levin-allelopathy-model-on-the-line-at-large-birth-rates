# The Durrett-Levin allelopathy model on the line at large birth rates

Zenodo: [doi:10.5281/zenodo.25627195](https://doi.org/10.5281/zenodo.25627195) (all versions).

Yitzchak Shmalo

In the model of Durrett and Levin two types compete for the sites of a lattice. Type 1 has the smaller birth rate, and
it raises the death rate of a neighbouring particle of type 2 by gamma times the fraction of neighbours of type 1. The
paper studies the model on the integers with nearest-neighbour interaction, birth rates beta and r beta with r >= 1,
and death rate 1.

It constructs rational functions g_0(r), g_1(r), ... such that, for every n and all large beta, type 2 wins if gamma
is below g_0 + g_1/beta + ... + g_n/beta^n by a small multiple of beta^(-n), and type 1 wins if gamma is above it by
such a multiple. Here g_0 = 2(r-1), g_1 = 6(r-1), g_2 = 2(r-1)(9r+1)/r, and g_3 is computed. In particular, for r > 1
type 2 wins at gamma = 2(r-1) when beta is large. The paper also shows that, for all values of the rates, no
translation invariant stationary law has both types, and that near the dividing value the rescaled interface
converges to Brownian motion with drift.

## Contents

- `paper.tex`, [`paper.pdf`](paper.pdf): the paper.
- `code/coefficients.py`: the coefficients of the expansion of the drift, in exact arithmetic.
- `code/ratfun.py`: arithmetic for rational functions of two variables, used by `coefficients.py`.
- `code/check_forward.py`: a second computation of the same coefficients from the process seen from the interface.
- `code/check_finite_A.py`: the stationary speed of the interface at a finite birth rate, in a truncated frame.

## Running the programs

Python 3 is needed, and NumPy for `check_finite_A.py`.

```
cd code
python coefficients.py 4 3
python check_forward.py 6
python check_finite_A.py
```

In the output the birth rate beta is written as `A`. Each program runs in less than two minutes on a laptop.
