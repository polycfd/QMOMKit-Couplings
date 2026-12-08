# CQMOM transport of particle sizes and velocities in one dimension

Transport of the moments of a number density of particles with a size and a velocity in one space dimension, with the fluxes in physical space built
from the weighted points that the CQMOM of [QMOMKit](https://github.com/polycfd/QMOMKit) reconstructs, with first-order finite volumes and forward
Euler. CQMOM reconstructs the sizes with classical QMOM and the velocities of each size with classical QMOM or with HyQMOM, so the code shows how a
host uses HyQMOM as one coordinate of a CQMOM hierarchy. A QMOMKit configuration file sets the node counts and the QMOM families of each run.
`cqmomTransport1D.cc` holds only `main()`, with the time loop and every call to QMOMKit, and the other files hold the parts that do not involve
QMOMKit. The case is a crossing of two groups of particles of different sizes with an exact solution.

The coupling needs `hyperbolic` coordinates in CQMOM, which QMOMKit added in version 1.2.

## Model

The phase-space coordinates are the size $d$ and the velocity $u$ of the particles. Without forces, collisions and growth, the number density
$n(x, d, u, t)$ obeys

```math
  \frac{\partial n}{\partial t} + u \frac{\partial n}{\partial x} = 0 ,
```

so every particle keeps its size and its velocity. The code transports raw moments $M_{k,l} = \iint d^k u^l n \, dd \, du$:

```math
  \frac{\partial M_{k,l}}{\partial t} + \frac{\partial M_{k,l+1}}{\partial x} = 0 .
```

The fluxes contain moments that the transported moments do not, and CQMOM [Yuan & Fox, 2011] closes them. With the node counts $N_d$ and $N_u$, it
first reconstructs up to $N_d$ sizes $d_i$ with their weights from $M_{0,0}, \ldots, M_{2N_d-1,0}$. It then reconstructs the velocities $u_{ij}$ of
each size $d_i$ from the moments of $u$ conditioned on $d_i$, which follow from $M_{k,l}$ with $k < N_d$ and $l \ge 1$:

- Classical QMOM reconstructs up to $N_u$ velocities from the conditioned moments up to order $2N_u - 1$.
- HyQMOM [Fox & Laurent, 2022] reconstructs up to $N_u + 1$ velocities from the conditioned moments up to order $2N_u$.

Each cell therefore transports $2N_d + N_d (2N_u - 1)$ moments with classical QMOM and $2N_d + 2N_d N_u$ with HyQMOM, and the weighted points
$(d_i, u_{ij})$ give every flux.

## How the code uses QMOMKit

Each run reads its CQMOM case from a QMOMKit configuration file in `configurations/`. `N2x1_hyperbolic.qmom`, for example, sets the size $d$ and the
velocity $u$ as the coordinates, with classical QMOM for $d$ and HyQMOM for $u$:

```ini
[phase_space]
names = d, u
node_counts = 2, 1
qmom_family = classical, hyperbolic
conditioning_order = 0, 1

[qmom]
adaptive = true
```

The conditioning order `0, 1` reconstructs $d$ first. The adaptive reconstruction, the default, returns fewer weighted points where the moments of a
cell support fewer than the node counts allow, for example because the cell holds a single size. A case file also needs initial moments, from
`[initial]` or `[moments]`. The files give an `[initial]` distribution that the code does not use, since every cell gets the exact moments of the
case. The three files differ only in `node_counts` and `qmom_family`.

`main()` loads the case, sets the cutoff and prepares the case once:

```cpp
auto configured_case = qmomkit::config::load_cqmom(settings.configuration);
qmomkit::CqmomCase case_definition = std::move(configured_case).value();
case_definition.qmom_options.cutoff = 1.0e-10;
const qmomkit::CqmomPreparedCase cqmom_case(case_definition);
const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(cqmom_case.hierarchy());
qmomkit::CqmomMomentData cell_moments{layout, {}};
```

A faulty file stops the run with QMOMKit's message, which names the file and the line. `layout.required_indices` lists the exponents $(k, l)$ of the
moments that CQMOM reads, and these are the moments that every cell stores, in the same order. In every step, `main()` does the following for each
cell:

1. `cell_moments.values` takes the moments of the cell, and `cqmom_case.state_candidate(cell_moments)` creates a state from them. A cell whose
   $M_{0,0}$ is below `QmomOptions::cutoff` is `empty`, has no state and sends no flux. Any other status stops the run with QMOMKit's message.
2. The moments of the state, `state.moment_values()`, replace the moments of the cell.
3. `state.quadrature().weights()` holds the weights of the weighted points, `state.quadrature().abscissas()[0][p]` the size and
   `state.quadrature().abscissas()[1][p]` the velocity of the weighted point $p$.

The cutoff has no key in the configuration file, so the code sets it before it prepares the case. Numerical diffusion carries small amounts of
particles ahead of the blocks, and in these nearly empty cells, a size branch of negligible weight can hold weighted points far outside the velocities
of the particles, which would set the time step. The code therefore sets the cutoff to $10^{-10}$ instead of the default $10^{-30}$, which leaves the
emptiest of these cells empty. Cells just above the cutoff can still hold such weighted points, which costs the runs with HyQMOM additional steps, as
the Results section describes. An empty cell keeps its moments, to which the fluxes from its neighbors add, so the transport stays conservative.

**The moments and the weighted points form one unit.** The moments of the state replace those of the cell, following QMOMKit's coupling guide, which
stores the moments of each state back into the host's storage. The weighted points carry the fluxes, so the transport then changes the moments of the
same weighted points that it moves.

## Flux and time step

The face between the cells L and R gets the kinetic flux of Desjardins, Fox & Villedieu (2008). The weighted points of L that move toward R and those
of R that move toward L carry their moments through the face:

```math
  F_{k,l} = \sum_{p \in L} w_p \max(u_p, 0)\, d_p^k u_p^l + \sum_{p \in R} w_p \min(u_p, 0)\, d_p^k u_p^l .
```

Each face flux leaves one cell and enters the other, so the transport is conservative. The time step follows in each step from the Courant number 0.9,
the cell size $h$ and the largest $|u_p|$ of all weighted points, $\Delta t \, |u_p| / h \le 0.9$, which keeps the weights positive. The last step
before an output time ends on it.

## Case

| `--case` | Setup | Domain | Cells | Output times |
|---|---|---|---|---|
| `crossing` | two blocks with $M_{0,0} = 1$ on $[0.25, 0.35]$ and on $[0.65, 0.75]$, of particles of the sizes 1 and 2, whose velocities are normally distributed with the standard deviation 0.1 around the mean velocities 0.5 and -0.5 | $[0, 1]$, periodic | 600 | every 0.1 up to 0.8 |

Moved with their mean velocities, the blocks overlap completely in the center of the domain at $t = 0.4$ and separate again, as in the case
`lm-crossing-b` of [HyQMOM-FV-1D](../HyQMOM-FV-1D/README.md), and the spread of the velocities smears each block as it moves. All particles of a block
have the same size, so with $N_d = 2$, the sizes of a cell are those of its blocks, and the velocities of each size are those of one block. `--cells`
overrides the number of cells.

## Exact solution

Every particle keeps its size and its velocity, so the particles at the position $x$ at time $t$ are those that started at $x - u t$. All particles of
a block have the same size $d_b$, so the moment $M_{k,l}$ of a block is $d_b^k$ times its moment of $u^l$. This moment integrates the normal
distribution over the velocities that carry particles of the block to the position, which a recursion gives in closed form, and a composite
Gauss-Legendre rule averages it over the cell. Particles that cross the periodic boundaries count as well.

## Building

Build and install QMOMKit as described in its installation guide, then:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DQMOMKIT_DIR=/path/to/qmomkit/install
cmake --build build -j
```

`QMOMKIT_DIR` is the QMOMKit install prefix and can also be set in the environment.

## Running and output

`run_all.sh` runs the case with every configuration file and makes the plot, which takes about 11 seconds:

```bash
./run_all.sh
```

A single run, from the directory `build`:

```bash
cd build
./cqmomTransport1D --case crossing --configuration ../configurations/N2x1_hyperbolic.qmom
```

The configuration file `N<Nd>x<Nu>_<family>.qmom` holds the node counts $N_d$ and $N_u$ and the family of the velocity. Each run writes into
`output/<case>/`, which `--output` changes, and names its files after the configuration file:

- `N<Nd>x<Nu>_<family>_t<time>.txt` at $t = 0$ and at every output time, with the column `x` of the cell centers and the moments $M_{0,0}$, $M_{1,0}$
  and $M_{0,1}$ as computed, `m00`, `m10` and `m01`, and exact, `exact_m00`, `exact_m10` and `exact_m01`;
- `N<Nd>x<Nu>_<family>_summary.txt`, the errors and other lines that the run also prints.

A run that stops prints the reason and returns 1. When QMOMKit cannot create the state of a cell, the run also writes the reason into the summary
file.

`plot_cqmom.py` plots $M_{0,0}$ over $x$ at four output times, with the exact solution and every run in each panel, into
`output/figures/<case>_m00.pdf`:

```bash
python3 ../plot_cqmom.py output crossing
```

## Results

```bash
for configuration in ../configurations/*.qmom; do ./cqmomTransport1D --case crossing --configuration "$configuration"; done
python3 ../plot_cqmom.py output crossing
```

At $t = 0.8$:

| configuration | velocity | velocities per size | moments per cell | steps | relative L1 error of $M_{0,0}$ |
|---|---|---|---|---|---|
| `N2x2_classical.qmom` | classical QMOM, $N_u = 2$ | 2 | 10 | 407 | 0.643 |
| `N2x1_hyperbolic.qmom` | HyQMOM, $N_u = 1$ | 2 | 8 | 1613 | 0.128 |
| `N2x2_hyperbolic.qmom` | HyQMOM, $N_u = 2$ | 3 | 12 | 1400 | 0.0613 |

In every run, the two sizes keep the blocks apart, and the blocks pass through each other. The first two runs hold up to two velocities per size. With
classical QMOM, which reconstructs them from the velocity moments up to order 3, each block splits into two groups of particles that move apart with
these velocities, and each block becomes two steps of $M_{0,0}$. With HyQMOM, which reconstructs them from the velocity moments up to order 2, each
block spreads smoothly as in the exact solution. With the same node count as the classical run, HyQMOM reconstructs up to three velocities per size
from the velocity moments up to order 4, and the error falls to half. HyQMOM also returns weighted points of negligible weight at large velocities,
which set the time step, so the runs with HyQMOM need more steps.

All runs keep the total $M_{0,0}$ to within $10^{-12}$.

## Code map

| File | Content |
|---|---|
| `cqmomTransport1D.cc` | `main()`: the QMOMKit case from the configuration file, the moment layout, the state of every cell, the replacement of its moments, the fluxes through the faces and the time step |
| `configurations/` | the QMOMKit configuration files, one for each run of the Results section |
| `settings.hpp`, `settings.cc` | the command line |
| `cases.hpp`, `cases.cc` | the case and the mesh, with the neighbors of each cell |
| `exact_solution.hpp`, `exact_solution.cc` | the exact cell averages of the moments |
| `fluxes.hpp`, `fluxes.cc` | the kinetic flux, built from the weighted points of each cell |
| `output.hpp`, `output.cc` | the profiles and the summary |
| `plot_cqmom.py` | the plot |
| `run_all.sh` | every run of the Results section, with the plot |

Only `cqmomTransport1D.cc` calls QMOMKit, and everything from QMOMKit carries the prefix `qmomkit::`. The other files use the namespace
`cqmom_transport`.

## References

- O. Desjardins, R. O. Fox, P. Villedieu, A quadrature-based moment method for dilute fluid-particle flows, J. Comput. Phys. 227 (2008) 2514-2539,
  [doi:10.1016/j.jcp.2007.10.026](https://doi.org/10.1016/j.jcp.2007.10.026).
- R. O. Fox, F. Laurent, Hyperbolic quadrature method of moments for the one-dimensional kinetic equation, SIAM J. Appl. Math. 82 (2022) 750-771,
  [doi:10.1137/21M1406143](https://doi.org/10.1137/21M1406143).
- C. Yuan, R. O. Fox, Conditional quadrature method of moments for kinetic equations, J. Comput. Phys. 230 (2011) 8216-8246,
  [doi:10.1016/j.jcp.2011.07.020](https://doi.org/10.1016/j.jcp.2011.07.020).
