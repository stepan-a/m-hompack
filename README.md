# HOMPACK90 for MATLAB

MATLAB MEX interface to [HOMPACK90](https://github.com/vtopt/hompack90) (ACM
TOMS Algorithm 777), a suite of Fortran 90 subroutines for solving nonlinear
systems of equations by globally convergent homotopy methods.

Three algorithms are available (ODE-based, normal flow, augmented Jacobian),
each supporting dense and sparse Jacobians and three problem types:

|               | x = f(x)  | F(x) = 0  | rho(a, lambda, x) = 0 |
|---------------|-----------|------------|------------------------|
| **ODE-based** | `fixpdf`  | `fixpdf`   | `fixpdf`               |
| **Normal flow** | `fixpnf` | `fixpnf`  | `fixpnf`               |
| **Augmented Jacobian** | `fixpqf` | `fixpqf` | `fixpqf`        |

Sparse variants: `fixpds`, `fixpns`, `fixpqs` (same interface, Jacobian
callback must return a MATLAB sparse matrix).

A dedicated polynomial system solver `polsys1h` is also provided.

## Requirements

- MATLAB (tested with R2025b)
- A Fortran compiler (`gfortran` or Intel Fortran `ifx`/`ifort`)
- [Meson](https://mesonbuild.com/) (>= 0.55) and [Ninja](https://ninja-build.org/)

## Installation

Clone the repository with its submodule:

```bash
git clone --recurse-submodules <repository-url>
cd hompack
```

If you already cloned without `--recurse-submodules`:

```bash
git submodule update --init
```

## Building the MEX files

Configure and build with Meson:

```bash
meson setup build -Dmatlab_root=/path/to/MATLAB/R2025b
meson compile -C build
```

Then copy the compiled MEX files into `matlab/private/`:

```bash
cp build/*.mexa64 matlab/private/
```

The extension depends on the platform: `.mexa64` (Linux), `.mexmaca64` (macOS
Apple Silicon), `.mexmaci64` (macOS Intel), `.mexw64` (Windows).

### Build options

| Option           | Default  | Description                              |
|------------------|----------|------------------------------------------|
| `matlab_root`    | *(required)* | Path to the MATLAB installation      |
| `matlab_release` | `2025b`  | MATLAB release identifier (version stamp)|

### Alternative: building from MATLAB

A MATLAB-based build script is also available as a fallback:

```matlab
cd src
build_hompack          % build all 7 MEX files
build_hompack('clean') % remove compiled files
```

This requires `mex` to be configured for Fortran (`mex -setup fortran`). This
method has only been tested on Linux.

## Running the tests

From MATLAB:

```matlab
addpath matlab test
test_all
```

This runs five test scripts:

| Test              | Problem                                              |
|-------------------|------------------------------------------------------|
| `test_fixpnf`     | Brown's function (N=5), normal flow                  |
| `test_fixpqf`     | Brown's function (N=5), augmented Jacobian           |
| `test_fixpdf`     | Brown's function (N=5), ODE-based                    |
| `test_polsys1h`   | Two quadrics (N=2, total degree 4)                   |
| `test_sparse`     | Tridiagonal BVP (N=8), all three sparse algorithms   |

Expected output ends with `=== ALL TESTS PASSED ===`.

## Usage

### Zero-finding (dense)

```matlab
addpath matlab

% Define F(x) and its Jacobian
f    = @(x) [x(1)^2 + x(2) - 1; x(1) + x(2)^2 - 1];
fjac = @(x) [2*x(1), 1; 1, 2*x(2)];

x0 = [0.5; 0.5];
[x, lambda, info] = fixpnf(x0, f, fjac);
```

### Zero-finding (sparse)

```matlab
f     = @(x) my_sparse_system(x);
fjacs = @(x) my_sparse_jacobian(x);   % must return sparse matrix

[x, lambda, info] = fixpqs(x0, f, fjacs);
```

### Polynomial systems

```matlab
% x1^2 + x2 - 1 = 0
% x1 + x2^2 - 1 = 0
numt = [3; 3];
coef = [1 1 -1; 1 1 -1];
kdeg = zeros(2, 2, 3);
kdeg(1,1,1) = 2;                      % x1^2
kdeg(1,2,2) = 1;                      % x2
kdeg(2,1,2) = 1;                      % x1
kdeg(2,2,1) = 2;                      % x2^2

[roots, info] = polsys1h(numt, coef, kdeg);
```

### Common options

All dense/sparse drivers accept these name-value pairs:

| Option      | Default  | Description                              |
|-------------|----------|------------------------------------------|
| `'problem'` | `'zero'` | `'zero'`, `'fixpoint'`, or `'homotopy'`  |
| `'ansre'`   | `1e-10`  | Relative answer tolerance                |
| `'ansae'`   | `1e-10`  | Absolute answer tolerance                |
| `'trace'`   | `0`      | Tracing output (0 = off)                 |
| `'maxcall'` | `3`      | Max restarts on IFLAG 2 or 3             |

See `help fixpnf`, `help fixpdf`, `help polsys1h`, etc. for full details.

### Return values

All drivers return `[x, lambda, info]` where:

- `x` -- solution vector
- `lambda` -- homotopy parameter (1.0 on success)
- `info.iflag` -- return flag (1 = normal termination)
- `info.nfe` -- number of function evaluations
- `info.arclen` -- arc length of the homotopy path

## Project layout

```
hompack/
├── f90/                 HOMPACK90 Fortran source (git submodule)
│   └── src/
│       ├── HOMPACK90.f  Core algorithms and modules
│       └── LAPACK.f     Required LAPACK/BLAS routines
├── meson.build          Meson build system
├── meson_options.txt    Build options
├── src/                 MEX gateway and build system
│   ├── build_hompack.m  Alternative MATLAB-based build script
│   ├── gateway_*.F90    MEX entry points
│   ├── callback*.F90    MATLAB↔Fortran callback layer
│   └── fortran_mexapi_version.F.in  MEX API version stub template
├── matlab/              MATLAB wrapper functions
│   ├── fixp[dnq][fs].m  Dense/sparse driver wrappers
│   ├── polsys1h.m       Polynomial solver wrapper
│   └── private/         Compiled MEX binaries
└── test/                Test suite
    ├── test_all.m       Run all tests
    └── test_*.m         Individual test scripts
```

## License

The MATLAB wrapper code in this repository (`src/`, `matlab/`, `test/`) is
released under the
[CC0 1.0 Universal](https://creativecommons.org/publicdomain/zero/1.0/) public
domain dedication. The Fortran source code in the `f90/` submodule is copyright ACM and
distributed under the
[ACM Software License Agreement](f90/LICENSE).

## References

Watson, L. T., Sosonkina, M., Melville, R. C., Morgan, A. P., and Walker, H. F.
*Algorithm 777: HOMPACK90: A Suite of Fortran 90 Codes for Globally Convergent
Homotopy Algorithms.* ACM Trans. Math. Softw. 23(4), 514--549, 1997.
[doi:10.1145/279232.279235](https://doi.org/10.1145/279232.279235)
