# hpolytope-cpp
[![CI](https://github.com/diegostefano/hpolytope-cpp/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/diegostefano/hpolytope-cpp/actions/workflows/ci.yml)
[![Latest release](https://img.shields.io/github/v/release/diegostefano/hpolytope-cpp)](https://github.com/diegostefano/hpolytope-cpp/releases/latest)
[![License](https://img.shields.io/badge/license-GPL--3.0--or--later-blue)](LICENSE)

## Overview

hpolytope-cpp is a C++20 library for convex polytopes described by linear
inequalities $Ax \le b$. It was written primarily with robust model predictive control (MPC) application in mind, so the features available are those needed in this kind of controller.

The API covers intersection, Minkowski sum, Pontryagin difference, linear maps
and preimages, as well as containment, emptiness, support functions, vertex
enumeration, and removal of redundant inequalities. 

Eigen handles the matrix
operations, and cddlib provides linear programming and the double-description
method.

## Requirements

- C++20 compiler, CMake 3.20 or later.
- Eigen 3 and cddlib.
- GoogleTest for the test suite (enabled by default).

## Installation

Install the build and test dependencies on Ubuntu 24.04, then build and
install from the repository root.

```sh
sudo apt update
sudo apt install g++ cmake make pkg-config libcdd-dev libeigen3-dev libgtest-dev
cmake -S . -B build
cmake --build build
cmake --install build --prefix "$HOME/.local"
```

Set `-DBUILD_SHARED_LIBS=ON` at configure time to build a shared library or
`-DHPOLYTOPE_USE_GMP=ON` to select GMP arithmetic. A static package requires
the matching cddlib arithmetic variant when a downstream project links it.

## Usage

### Installed package

```cmake
find_package(hpolytope CONFIG REQUIRED)
add_executable(example main.cpp)
target_link_libraries(example PRIVATE hpolytope::hpolytope)
```

Pass `-DCMAKE_PREFIX_PATH="$HOME/.local"` when configuring the application if
CMake needs the installation prefix to locate the package.

### Source checkout

With the repository at `external/hpolytope-cpp`, link the library to your
application in its `CMakeLists.txt`.

```cmake
add_subdirectory(external/hpolytope-cpp)
add_executable(example main.cpp)
target_link_libraries(example PRIVATE hpolytope::hpolytope)
```

### Examples

Both examples use the diamond $Q = \{ (x, y) : |x| + |y| \le 1 \}$ from
Figures 7 and 8 of [1]. Each row of a matrix below gives one inequality.

```cpp
#include <Eigen/Dense>
#include <hpolytope-cpp/hpolytope.hpp>

int main() {
    using hpolytope::HPolytope;

    Eigen::Matrix<double, 4, 2> axes, diagonals;
    axes << 1, 0, -1, 0, 0, 1, 0, -1;
    diagonals << 1, 1, 1, -1, -1, 1, -1, -1;

    const HPolytope diamond(diagonals, Eigen::Vector4d::Ones());
    const HPolytope large_square(axes, Eigen::Vector4d::Constant(2));
    const HPolytope unit_square(axes, Eigen::Vector4d::Ones());

    const auto difference = large_square.pontryaginDiff(diamond); // Fig. 7
    const auto sum = unit_square.minkowskiSum(diamond);           // Fig. 8
}
```

**Pontryagin difference.** For $P = [-2, 2]^2$, the translations that keep
the whole diamond inside $P$ form the square $P \ominus Q = [-1, 1]^2$.

![A diamond inside a square and the smaller square obtained by the Pontryagin difference](docs/images/pontryagin-difference.png)

*Figure 7 from [1].*

**Minkowski sum.** For $P = [-1, 1]^2$, adding each point of $P$ to each
point of $Q$ gives the octagon $P \oplus Q$ bounded by $|x| \le 2$,
$|y| \le 2$, and $|x| + |y| \le 3$.

![A square and a diamond and the octagon obtained by their Minkowski sum](docs/images/minkowski-sum.png)

*Figure 8 from [1].*

### Operations

In the table, $P = \{x \in \mathbb{R}^n \mid Ax \le b\}$ is the polytope
on which a method is called, and $Q$ is the other polytope in a binary operation.

| Operation | Mathematical representation | C++ signature |
| --- | --- | --- |
| Construct from inequalities | $P = \{x \mid Ax \le b\}$ | `HPolytope(const Eigen::MatrixXd &A, const Eigen::VectorXd &b)` |
| Construct an empty polytope | $P = \varnothing \subseteq \mathbb{R}^n$ | `HPolytope(size_t dimension)` |
| Test emptiness | $P = \varnothing$ | `bool isEmpty() const` |
| Point membership | $x \in P$ | `bool contains(const Eigen::VectorXd &point) const`<br>`bool operator>=(const Eigen::VectorXd &point) const` |
| Polytope containment | $Q \subseteq P$ | `bool contains(const HPolytope &poly) const`<br>`bool operator>=(const HPolytope &poly) const` |
| Set equality | $P = Q$ | `bool operator==(const HPolytope &rhs) const` |
| Intersection | $P \cap Q$ | `HPolytope operator&(const HPolytope &rhs) const` |
| Minkowski sum | $P \oplus Q = \{p + q \mid p \in P,\ q \in Q\}$ | `HPolytope minkowskiSum(const HPolytope &rhs) const`<br>`HPolytope operator+(const HPolytope &rhs) const` |
| Pontryagin difference | $P \ominus Q = \{x \mid x + Q \subseteq P\}$ | `HPolytope pontryaginDiff(const HPolytope &rhs) const`<br>`HPolytope operator-(const HPolytope &rhs) const` |
| Linear image | $MP = \{Mx \mid x \in P\}$ | `HPolytope linearMap(const Eigen::MatrixXd &M) const`<br>`HPolytope operator*(const Eigen::MatrixXd &M, const HPolytope &P)` |
| Linear preimage | $\{x \mid Mx \in P\} = \{x \mid AMx \le b\}$ | `HPolytope preImage(const Eigen::MatrixXd &M) const` |
| Support function | $h_P(d) = \sup_{x \in P} d^\top x$ | `double supportFunction(const Eigen::VectorXd &direction) const` |
| Enumerate generators | A set $G$ with $P = \mathrm{conv}(G)$ for bounded $P$ | `std::vector<Eigen::VectorXd> generators() const` |

Constraint coefficients, bounds, and vertex coordinates passed to the cddlib
backend must be finite. Support directions must also be finite, including when
generators are cached. Invalid values raise `std::invalid_argument`.

The support function returns $-\infty$ for an empty set and $+\infty$ when a
nonempty set is unbounded in the requested support direction. LP-based
evaluation scales nonzero directions by their infinity norm and rescales the
optimal value to the original direction.

The Pontryagin difference returns an empty set if the right operand has support
$+\infty$ along a constraint normal of the left operand with a finite bound.
An empty right operand raises `std::invalid_argument`.

Vertex-based linear images require bounded inputs, so coordinate-wise centering and scaling improve floating-point accuracy for axis-aligned thin images and LP support queries. But nearly dependent directions remain problematic, while GMP provides exact rational arithmetic within cddlib before double-precision export, which raises `std::overflow_error` for nonfinite coefficients or bounds.

`linearMap()` and `preImage()` throw `std::invalid_argument` when the domain
or codomain has dimension zero.

## Testing

### Testing locally

After building, run the test suite from the repository root.

```sh
ctest --test-dir build --output-on-failure
```

### Testing with Docker

CI builds this Dockerfile and runs the same CTest suite in both cddlib
arithmetic modes.

```sh
docker build --build-arg HPOLYTOPE_USE_GMP=OFF -t hpolytope-cpp:double .
docker run --rm hpolytope-cpp:double

docker build --build-arg HPOLYTOPE_USE_GMP=ON -t hpolytope-cpp:gmp .
docker run --rm hpolytope-cpp:gmp
```

## License

The hpolytope-cpp source code is licensed under the GNU General Public
License, version 3 or, at your option, any later version. See [LICENSE](LICENSE).

## Reference

[1] Mato Baotic, "Polytopic Computations in Constrained Optimal Control,"
*Automatika*, vol. 50, no. 3-4, pp. 119-134, 2009.
