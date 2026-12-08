# CQMOM transport in two dimensions

Transport of the velocity moments of a number density in two space dimensions, with the fluxes in physical space built from the weighted points that
the CQMOM of [QMOMKit](https://github.com/polycfd/QMOMKit) reconstructs, with first-order finite volumes and forward Euler. The code shows how a host
obtains the weighted points of each cell from QMOMKit and builds the kinetic flux from them. `cqmomTransport2D.cc` holds only `main()`, with the time
loop and every call to QMOMKit, and the other files hold the parts that do not involve QMOMKit. The case is a crossing of two groups of particles with
an exact solution.

## Model

The phase-space coordinates are the velocity components $u$ and $v$ of the particles. Without forces and collisions, the number density
$n(x, y, u, v, t)$ obeys

```math
  \frac{\partial n}{\partial t} + u \frac{\partial n}{\partial x} + v \frac{\partial n}{\partial y} = 0 ,
```

so every particle keeps its velocity. The code transports raw moments $M_{k,l} = \iint u^k v^l n \, du \, dv$:

```math
  \frac{\partial M_{k,l}}{\partial t} + \frac{\partial M_{k+1,l}}{\partial x} + \frac{\partial M_{k,l+1}}{\partial y} = 0 .
```

The fluxes contain moments that the transported moments do not, and CQMOM [Yuan & Fox, 2011] closes them. With the node counts $N_u$ and $N_v$, it
first reconstructs up to $N_u$ values $u_i$ of $u$ with their weights from $M_{0,0}, \ldots, M_{2N_u-1,0}$. It then reconstructs up to $N_v$ values
$v_{ij}$ of $v$ for each $u_i$ from the moments of $v$ conditioned on $u_i$, which follow from $M_{k,l}$ with $k < N_u$ and $l = 1, \ldots, 2N_v - 1$.
Each cell therefore transports $2N_u + N_u (2N_v - 1)$ moments and holds up to $N_u N_v$ weighted points $(u_i, v_{ij})$, whose moments give every
flux.

## How the code uses QMOMKit

The hierarchy, the moment layout and the case are built once:

```cpp
const qmomkit::PhaseSpaceHierarchy hierarchy({Nu, Nv}, {0, 1});
const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
qmomkit::CqmomMomentData cell_moments(layout, moments.front());
qmomkit::CqmomCase case_definition{cell_moments};
case_definition.qmom_options.rmin = 1.0e-2;
const qmomkit::CqmomPreparedCase cqmom_case(case_definition);
```

The conditioning order `{0, 1}` reconstructs $u$ first. The case is built from the moments of the first cell, but the code uses it only for the
hierarchy and the options of the states. `layout.required_indices` lists the exponents $(k, l)$ of the moments that CQMOM reads, and these are the
moments that every cell stores, in the same order. In every step, `main()` does the following for each cell:

1. `cell_moments.values` takes the moments of the cell, and `cqmom_case.state_candidate(cell_moments)` creates a state from them. A cell whose
   $M_{0,0}$ is below `QmomOptions::cutoff` is `empty`, has no state and sends no flux. Any other status stops the run with QMOMKit's message.
2. The moments of the state, `state.moment_values()`, replace the moments of the cell.
3. `state.quadrature().weights()` holds the weights of the weighted points, and `state.quadrature().abscissas()[d][p]` the velocity component $d$, 0
   for $u$ and 1 for $v$, of the weighted point $p$.

The default options of the case are adaptive. Where the moments of a cell support fewer weighted points than the node counts allow, for example
because the cell holds fewer velocities, QMOMKit returns fewer weighted points. An adaptive reconstruction accepts weighted points only if the
smallest weight of a branch is more than `rmin` times its largest weight. Where the two blocks meet, the default `rmin` of $10^{-10}$ accepts points
of negligible weight far outside the velocities of the particles, which would set the time step, so the code sets `rmin` to $10^{-2}$.

**The moments and the weighted points form one unit.** The moments of the state replace those of the cell, following QMOMKit's coupling guide, which
stores the moments of each state back into the host's storage. The weighted points carry the fluxes, so the transport then changes the moments of the
same weighted points that it moves.

## Flux and time step

The face between the cells L and R in the $x$ direction gets the kinetic flux of Desjardins, Fox & Villedieu (2008). The weighted points of L that
move toward R and those of R that move toward L carry their moments through the face:

```math
  F_{k,l} = \sum_{p \in L} w_p \max(u_p, 0)\, u_p^k v_p^l + \sum_{p \in R} w_p \min(u_p, 0)\, u_p^k v_p^l ,
```

and the faces in the $y$ direction get the same flux with $v_p$ in place of $u_p$ in the factors max and min. Each face flux leaves one cell and
enters the other, so the transport is conservative. The time step follows in each step from the Courant number 0.9, the cell size $h$ and the largest
$|u_p| + |v_p|$ of all weighted points, $\Delta t \, (|u_p| + |v_p|) / h \le 0.9$, which keeps the weights positive. The last step before an output
time ends on it.

## Case

| `--case` | Setup | Domain | Cells | Output times |
|---|---|---|---|---|
| `crossing` | two blocks with $M_{0,0} = 1$ on $[0.1, 0.3] \times [0.25, 0.45]$ and on $[0.55, 0.75] \times [0.1, 0.3]$, whose velocity components are normally distributed with the standard deviation 0.1 around the mean velocities $(1, 0.5)$ and $(-0.5, 1)$ | unit square, periodic | $100 \times 100$ | every 0.05 up to 0.6 |

The mean velocities cross at right angles. Moved with their mean velocities, the blocks overlap completely in the center of the domain at $t = 0.3$,
and the spread of the velocities smears each block as it moves. `--cells` overrides the number of cells per side.

## Exact solution

Every particle keeps its velocity, so the particles at the position $x$ at time $t$ are those that started at $x - u t$. The positions and the
velocity components in $x$ and in $y$ are independent, so the moment $M_{k,l}$ of a block is the product of a part in $x$ and $u$ and a part in $y$
and $v$. Each part integrates the normal distribution over the velocities that carry particles of the block to the position, which a recursion gives
in closed form, and a composite Gauss-Legendre rule averages it over the cell. Particles that cross the periodic boundaries count as well.

## Building

Build and install QMOMKit as described in its installation guide, then:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DQMOMKIT_DIR=/path/to/qmomkit/install
cmake --build build -j
```

`QMOMKIT_DIR` is the QMOMKit install prefix and can also be set in the environment.

## Running and output

`run_all.sh` runs the case with every node count of the Results section and makes the plot, which takes about 25 seconds:

```bash
./run_all.sh
```

A single run, from the directory `build`:

```bash
cd build
./cqmomTransport2D --case crossing --nodes 2 2
```

`--nodes` takes $N_u$ and $N_v$. Each run writes into `output/<case>/`, which `--output` changes:

- `N<Nu>x<Nv>_t<time>.txt` at $t = 0$ and at every output time, with the columns `x` and `y` of the cell centers and the moments $M_{0,0}$, $M_{1,0}$
  and $M_{0,1}$ as computed, `m00`, `m10` and `m01`, and exact, `exact_m00`, `exact_m10` and `exact_m01`;
- `N<Nu>x<Nv>_t<time>.vtk` with the same moments as cell data, and `N<Nu>x<Nv>.vtk.series`, which ParaView opens as one time series;
- `N<Nu>x<Nv>_summary.txt`, the errors and other lines that the run also prints.

A run that stops prints the reason and returns 1. When QMOMKit cannot create the state of a cell, the run also writes the reason into the summary
file.

`plot_cqmom.py` plots $M_{0,0}$ over the domain at four output times, the exact solution in the first row and every run below it, into
`output/figures/<case>_m00.pdf`:

```bash
python3 ../plot_cqmom.py output crossing
```

## Results

```bash
for n in 1 2 3; do ./cqmomTransport2D --case crossing --nodes $n $n; done
python3 ../plot_cqmom.py output crossing
```

At $t = 0.6$:

| $N_u \times N_v$ | moments per cell | relative L1 error of $M_{0,0}$ |
|---|---|---|
| $1 \times 1$ | 3 | 1.95 |
| $2 \times 2$ | 10 | 0.245 |
| $3 \times 3$ | 21 | 0.301 |

With $N_u \times N_v = 1 \times 1$, every cell holds a single weighted point at its mean velocity, so the blocks merge where they meet and move on
together as one streak. With $2 \times 2$, the weighted points represent the velocities of both blocks, and the blocks pass through each other and
separate as in the exact solution, though more smeared. With $3 \times 3$, the blocks separate as well, but a thin streak remains between them along
the path of the crossing, and the error is larger than with $2 \times 2$.

All runs keep the total $M_{0,0}$ to within $10^{-13}$.

## Code map

| File | Content |
|---|---|
| `cqmomTransport2D.cc` | `main()`: the hierarchy, the moment layout and the QMOMKit case, the state of every cell, the replacement of its moments, the fluxes through the faces and the time step |
| `settings.hpp`, `settings.cc` | the command line |
| `cases.hpp`, `cases.cc` | the case and the mesh, with the neighbors of each cell |
| `exact_solution.hpp`, `exact_solution.cc` | the exact cell averages of the moments |
| `fluxes.hpp`, `fluxes.cc` | the kinetic flux, built from the weighted points of each cell |
| `output.hpp`, `output.cc` | the text and VTK files and the summary |
| `plot_cqmom.py` | the plot |
| `run_all.sh` | every run of the Results section, with the plot |

Only `cqmomTransport2D.cc` calls QMOMKit, and everything from QMOMKit carries the prefix `qmomkit::`. The other files use the namespace
`cqmom_transport`.

## References

- O. Desjardins, R. O. Fox, P. Villedieu, A quadrature-based moment method for dilute fluid-particle flows, J. Comput. Phys. 227 (2008) 2514-2539,
  [doi:10.1016/j.jcp.2007.10.026](https://doi.org/10.1016/j.jcp.2007.10.026).
- C. Yuan, R. O. Fox, Conditional quadrature method of moments for kinetic equations, J. Comput. Phys. 230 (2011) 8216-8246,
  [doi:10.1016/j.jcp.2011.07.020](https://doi.org/10.1016/j.jcp.2011.07.020).
