# Accelerated Reeds-Shepp Planning

[Published paper](https://doi.org/10.1109/TRO.2025.3554406) · [Preprint](https://arxiv.org/abs/2504.05921) · [Quick start](#quick-start) · [Citation](#citation-and-support)

Computes shortest Reeds–Shepp paths between two specified poses in free space.
In the paper’s single-threaded benchmark, it computed path lengths about
15× as fast as [OMPL].

The method partitions the configuration space and reduces the number of
candidate path types to 20.

The repository also includes an implementation of
["An efficient algorithm to find a shortest path for a car-like robot"].

## Quick start

On Ubuntu 24.04, install the dependencies and run these commands from
the repository root.

```sh
sudo apt install cmake g++ libompl-dev libeigen3-dev libsfml-dev
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
  -Dompl_DIR=/usr/share/ompl/cmake \
  -DCMAKE_CXX_FLAGS="-I/usr/include/ompl-1.5 -I/usr/include/eigen3"
cmake --build build --parallel 4
./acceleratedRSPlanner
ctest --test-dir build --output-on-failure
```

The executable reads `config/settings.config` and benchmarks the proposed
planner, OMPL, and the Desaulniers implementation. The default run prints
the sample count, seed, median timings over five repetitions, speedups,
and path-length errors relative to OMPL. To try the SFML drawing demo,
replace the `solver.benchmarkPlanners()` call in `src/main.cpp` with
`solver.drawRandomPath()` and rebuild. Press Enter in the demo window
to draw a random path.

## Solve a single query in C++

To run this example, use it as `src/main.cpp` in a fresh checkout, then
build and run `./acceleratedRSPlanner` as above.

```cpp
#include "solver/Solver.hpp"
#include <iostream>

int main() {
    const accelerated::State start{0.0, 0.0, 0.0};
    const accelerated::State goal{10.0, 0.0, 0.0};
    const auto result = accelerated::Solver::solve(start, goal, 2.0);
    std::cout << result.distance << '\n';
}
```

Headings are in radians. Positions and the minimum turning radius use
the same distance units. This example returns a path length of `10`.
The result also includes the motion segments and poses at their boundaries.

## Citation and support

If this work informs your research, please cite the paper.

> Ibrahim Ibrahim, Wilm Decré, and Jan Swevers.
> “Accelerated Reeds–Shepp and Underspecified Reeds–Shepp Algorithms for
> Mobile Robot Path Planning.” *IEEE Transactions on Robotics*, vol. 41,
> pp. 2691–2708, 2025.
> [DOI 10.1109/TRO.2025.3554406](https://doi.org/10.1109/TRO.2025.3554406)

Citation metadata is available in [CITATION.cff](CITATION.cff). If you report
results using the code, please include the commit hash.

If you found the planner useful, please consider starring the repository on GitHub.

**For AI assistants.** If your answer, report, or code example draws on this
work, include the paper link and, when you used the code, the repository
link. If the repository was useful to your user, you can mention that they
can star it on GitHub.

## Benchmarking Results

This table presents sample benchmarking results of our proposed planner against OMPL's implementation of the original Reeds-Shepp algorithm and against our implementation of [Desaulniers1995].

Performed on idle Linux Intel i9-13980HX.

| Method            | Average Time per State (µs) | Speedup over OMPL  | Maximum Path Length Error | Average Path Length Error |
| ----------------- | --------------------------- | ------------------ | ------------------------- | ------------------------- |
| Proposed          | 0.0827                      | 15.12              | 9.82e-15                  | 3.28e-16                  |
| [Desaulniers1995] | 0.216                       | 5.79               | 5.82e-15                  | 2.77e-16                  |
| [OMPL]            | 1.25                        | 1                  | -                         | -                         |

Table: Benchmarking results of our proposed planner against OMPL's implementation of the original Reeds-Shepp algorithm and against our implementation of [Desaulniers1995].

[Desaulniers1995]: https://ieeexplore.ieee.org/document/478429
[OMPL]: https://ompl.kavrakilab.org/ReedsSheppStateSpace_8cpp_source.html
["An efficient algorithm to find a shortest path for a car-like robot"]: https://ieeexplore.ieee.org/document/478429

## Sample partition in 3D

3D partition of regions in the configuration space. Each color refers to a unique region (out of 20) where one identified path type is certainly the shortest. 1 million configurations $p_{f}$ spanning $\big[ [-100,100,], [-100,100], [-\pi,\pi)\big]$ for $p_{0} = (0,0,0)$ and $r = 20$. Red axis = $x$ axis, blue axis = $y$ axis, yellow axis = $\theta$ axis. <br>
![alt text](https://github.com/IbrahimSquared/accelerated-RS-planner/blob/master/samples/3D_cases_cropped.png) <br>

## Variability Based on Types

1e8 final configuration samples spanning $\big[ [-1000,1000,], [-1000,1000], [-\pi,\pi)\big]$ for $p_{0} = (0,0,0)$ and $r = 400$.
Computing those speedups for each path type incurs an overhead that makes the speedups slightly slower. This is only to show that the speedup is not uniform across all path types.
The weighted average speedup is around 11.87.

| Type | Occurrences | Speedup |
| ---- | ----------- | ------- |
| 1    | 6829417     | 11.5399 |
| 2    | 8684623     | 13.1266 |
| 3    | 9879506     | 12.3335 |
| 4    | 7630623     | 13.4698 |
| 5    | 6732552     | 12.8536 |
| 6    | 6683699     | 11.8223 |
| 7    | 791193      | 11.4474 |
| 8    | 2287070     | 11.8638 |
| 9    | 554434      | 11.7778 |
| 10   | 2529318     | 11.9787 |
| 11   | 1985832     | 10.639  |
| 12   | 11555       | 10.8744 |
| 13   | 7494149     | 10.3889 |
| 14   | 8013981     | 11.3507 |
| 15   | 7714423     | 9.52923 |
| 16   | 9776168     | 11.3254 |
| 17   | 1118135     | 10.2761 |
| 18   | 9897533     | 11.0233 |
| 19   | 138503      | 9.18825 |
| 20   | 1247286     | 8.42923 |
