# complex-2associahedra

Python scripts that compute virtual Poincaré polynomials of the complex 2-associahedra, together with the classical case of the moduli spaces of stable genus-0 curves. They accompany

> Nathaniel Bottman and Alexei Oblomkov, *A compactification of the space of marked vertical lines in C^2*, [arXiv:1910.02037](https://arxiv.org/abs/1910.02037).

## Files

| File | What it computes |
|---|---|
| `VP_of_2Mn-bar.py` | Virtual Poincaré polynomials of the complex 2-associahedra 2M_n-bar, and of fiber products of them, by a memoized recursion over boundary strata |
| `VP_of_M0n-bar.py` | Virtual Poincaré polynomials of M_{0,k+1}-bar, by the same kind of recursion; a check on the method |
| `Kr.py` | The faces of the associahedron K_r, enumerated as bracketings |

## Usage

Requires Python 3 and [SymPy](https://www.sympy.org). The file names contain hyphens, so load them by path:

```python
import importlib.util

def load(path):
    spec = importlib.util.spec_from_file_location(path.removesuffix(".py").replace("-", "_"), path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

m0n = load("VP_of_M0n-bar.py")
print(m0n.VP(5))   # [1, 1, x**2 + 1, x**4 + 5*x**2 + 1, x**6 + 16*x**4 + 16*x**2 + 1]

two = load("VP_of_2Mn-bar.py")
repo = two.Repo()                        # caches every polynomial it computes
print(repo.get_single_2ass((2, 2)))      # x**6 + 14*x**4 + 11*x**2 + 1
```

`VP(n)` returns the polynomials of M_{0,k+1}-bar for k = 1, ..., n.
`get_single_2ass(n)` takes n = (n_1, ..., n_r), the number of marked points on each of the r vertical lines.

## Status

Research code, written in 2018 and 2019. There are no tests; the M_{0,k+1}-bar values agree with the known Poincaré polynomials (for example 1 + 5x^2 + x^4 for M_{0,5}-bar).
