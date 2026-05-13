# LinAlgDat 2026 — Project B (Exercise 4)

Python implementation of Gaussian elimination operations for the LinAlgDat
Project B programming task at KU.

## Structure

```
.
├── Core/              # Vector.py and Matrix.py (from Project A — see below)
└── ProjectB/
    ├── GaussExtensions.py   # implementations (the file submitted to Absalon)
    ├── TestProjectB.py      # self-test runner
    ├── data_projectB.py     # self-test data
    └── README.md            # provider's run instructions
```

## Setup

`Core/Vector.py` and `Core/Matrix.py` are reused from Project A and are not
included in this repository. Copy them from your Project A workspace into a
`Core/` folder at the repo root before running the tests:

```
Core/
├── Vector.py
└── Matrix.py
```

`TestProjectB.py` resolves them via `sys.path.append('../Core')`, so the
folder must sit beside `ProjectB/`.

## Running the tests

```bash
cd ProjectB
python TestProjectB.py
```

Requires Python 3.6 or higher. No third-party dependencies.

## Implemented functions

In `ProjectB/GaussExtensions.py`:

- `ElementaryRowReplacement(A, i, m, j)` — `rᵢ + m·rⱼ → rᵢ`
- `ElementaryRowInterchange(A, i, j)` — `rᵢ ↔ rⱼ`
- `ElementaryRowScaling(A, i, c)` — `c·rᵢ → rᵢ`
- `ForwardReduction(A)` — echelon form
- `BackwardReduction(A)` — reduced echelon form from an echelon matrix
- `GaussElimination(A, b)` — solves `Ax = b`

Pivot comparisons use a tolerance (`TOL = 1e-9`) rather than exact equality
to zero, to stay robust against floating-point rounding accumulated during
forward reduction.
