# Hybrid Differential Dynamic Programming in Julia

This module provides the solver of Hybrid Differential Dynamic Programming (HDDP) that is a trajectory optimization method for nonlinear systems. This module is written in Julia language.

## How to Run This Package

1. Clone this repository.
```
git clone git@github.com:naoyaozaki/HybridDifferentialDynamicProgramming.jl.git
```

1. Change directory to `HybridDifferentialDynamicProgramming.jl` directory and run Julia.

2. Enter package mode by typing `]`.

3. Activate the `HybridDifferentialDynamicProgramming` package by typing

```
pkg> activate .
pkg> instantiate
```

4. (If necessary) Run test code by typing `test` in the package mode

5. Exit the package mode by typing delete key

## MSJL low-thrust TOML files

Use the [MSJL example and HDDP supplement](data/msjl/README.md) to optimize one
fixed-time, two-body forward arc. The updated MSJL guess and HDDP diagnostics
are saved separately. See the [worked example](docs/review/2026-12-12-msjl/hddp-msjl.pdf).

## Reference

1. David H. Jacobson, and David Q. Mayne, "Differential Dynamic Programming," New York: American Elsevier Pub. Co., 1970.
2. Gregory Lantoine and Ryan P. Russell, "A Hybrid Differential Dynamic Programming Algorithm for Constrained Optimal Control Problems. Part 1: Theory," Journal of Optimization Theory and Applications, Vol. 154, No. 2, pp. 418-442, 2012.
3. Gregory Lantoine and Ryan P. Russell, "A Hybrid Differential Dynamic Programming Algorithm for Constrained Optimal Control Problems. Part 2: Application," Journal of Optimization Theory and Applications, Vol. 154, No. 2, pp. 418-442, 2012.
