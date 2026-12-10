# Collective dynamics and segregation model

This repository contains a Fortran simulation of how individual and collective
preferences can shape the spatial distribution of agents. It is inspired by the
model in:

> Sébastian Grauwin, Eric Bertin, Rémi Lemoy, and Pablo Jensen,
> “Competition between collective and individual dynamics,”
> *Proceedings of the National Academy of Sciences* 106(49), 20622–20626 (2009).
> [doi:10.1073/pnas.0906263106](https://doi.org/10.1073/pnas.0906263106) |
> [arXiv:0907.2167](https://arxiv.org/abs/0907.2167)

The paper studies how cooperation can change the outcome of a segregation
model. This code explores a related mechanism on a periodic square lattice:
agents occupy sites, the lattice is divided into blocks, and movement decisions
depend on the density of the blocks involved.

## Model

The default lattice is `60 × 60`, divided into `10 × 10` blocks. Each site is
either occupied or empty; the initial occupied fraction is `rho_0`. At each
attempt, an occupied site is selected and proposes to move to one of its four
nearest-neighbor sites (with periodic boundaries). Moves into occupied sites
are rejected. Otherwise, a move with gain `G` is accepted with probability

```text
P(move) = 1 / (1 + exp(-G / T))
```

where `T` is the temperature, controlling the amount of randomness.

The paper-inspired parallel implementation (`main_parallel.f90`) uses a
block-density utility with a preferred density of one half:

```text
u(rho) = 2 rho                              when rho <= 1/2
         m + 2 (1 - m) (1 - rho)           when rho > 1/2

ell(rho) = integral from 0 to rho of u(rho') d rho'
```

For a move between blocks, its gain combines the change in the collective
utility `U = sum_q rho_q u(rho_q)` and the change in the potential
`L = sum_q ell(rho_q)`:

```text
G = (1 - alpha) Delta L + alpha Delta U
```

Here `alpha` controls the balance between these terms, and `m` sets the utility
at the preferred density. The model is a simplified, paper-inspired lattice
simulation; it should not be interpreted as a complete reproduction of every
detail or result in the paper.

## Build

Requirements: GNU Fortran (`gfortran`). The parallel version additionally
requires compiler support for OpenMP (`-fopenmp`).

Build the parallel implementation:

```bash
./build-parallel.sh main_parallel
```

Build the serial implementation:

```bash
./build.sh main
```

Both scripts place the executable in `builds/`. The command-line options are:

| Option | Long form | Meaning |
| --- | --- | --- |
| `-r0` | `--rho-0` | Initial occupied fraction |
| `-a` | `--alpha` | Cooperation parameter |
| `-m` | `--magnetization` | Utility parameter `m` (used by the parallel implementation) |
| `-T` | `--temperature` | Temperature |
| `-t` | `--time-steps` | Number of sweeps; each sweep attempts one move per agent |
| `-s` | `--seed` | Number of independent realizations |

For example, after building the parallel version:

```bash
mkdir -p data
./builds/main_parallel.out -T 0.2 -r0 0.5 -a 0.5 -m 0.8 -s 12 -t 10000
```

The `execution.sh` and `execution-parallel.sh` scripts show parameter sweeps
using the serial and parallel executables, respectively. Their full sweeps can
take a long time to run.

## Output

The parallel executable writes one row per realization to
`data/heterogeneity-rho=<rho_0>-alpha=<alpha>-T=<T>.dat`. The columns are:

1. `H`: block-density variance divided by the expected variance for randomly
   distributed occupancy at the same mean density.
2. `U_star`: normalized sum of `rho_q * u(rho_q)` over blocks.
3. `L_star`: normalized sum of `ell(rho_q)` over blocks.
4. `b`: Sarle's bimodality coefficient for the block densities.
5. `rho_min`: minimum block density.
6. `rho_max`: maximum block density.

The serial `main` executable is an older, reduced implementation: it outputs
only the heterogeneity measure and uses a different gain calculation and
utility threshold. For results using the paper-inspired utility and the six
metrics above, use `main_parallel`.
