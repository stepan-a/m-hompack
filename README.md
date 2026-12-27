# HOMPACK90 for MATLAB and Octave

[![MEX files](https://github.com/stepan-a/m-hompack/actions/workflows/mex.yml/badge.svg?branch=master)](https://github.com/stepan-a/m-hompack/actions/workflows/mex.yml)
[![Release](https://img.shields.io/github/v/release/stepan-a/m-hompack)](https://github.com/stepan-a/m-hompack/releases)
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25684919-blue)](https://doi.org/10.5281/zenodo.25684919)
[![Interface: MIT](https://img.shields.io/badge/interface-MIT-blue)](LICENSE)
[![HOMPACK90: noncommercial use only](https://img.shields.io/badge/HOMPACK90-noncommercial_use_only-orange)](#license)

MATLAB and GNU Octave MEX interface to [HOMPACK90](https://github.com/vtopt/hompack90) (ACM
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

## Installation of the compiled MEX files

No compiler is needed. Download an archive from the
[releases](https://github.com/stepan-a/m-hompack/releases):

| Archive                                  | For                                 |
|------------------------------------------|-------------------------------------|
| `m-hompack-<version>-matlab-linux-x86_64.zip`   | MATLAB on Linux              |
| `m-hompack-<version>-matlab-windows-x86_64.zip` | MATLAB on Windows            |
| `m-hompack-<version>-matlab-macos-arm64.zip`    | MATLAB on macOS 14 or later, Apple Silicon |
| `m-hompack-<version>-matlab-macos-x86_64.zip`   | MATLAB on macOS 14 or later, Intel |
| `m-hompack-<version>-octave-linux-x86_64.zip`   | Octave on Linux (tested with 8.4 to 11.3) |
| `m-hompack-<version>-octave-windows-x86_64.zip` | Octave 10 or later on Windows (tested with 10.3 and 11.3) |
| `m-hompack-<version>-octave-macos-arm64.zip`    | Octave on macOS 14 or later, Apple Silicon (tested with 11.3) |

Extract it, and add its `matlab` folder to the path:

```matlab
addpath /path/to/m-hompack-<version>-<target>/matlab
```

The MEX files for MATLAB are built with MATLAB R2025b, and are not tested with
older releases.

On macOS, the system may block the MEX files, since they are not notarized by
Apple. In this case, run in a terminal:

```bash
xattr -dr com.apple.quarantine /path/to/m-hompack-<version>-<target>
```

HOMPACK90 is for noncommercial use only (see [License](#license)).

## Requirements to build from source

- MATLAB (tested with R2025b) or GNU Octave (tested with 8.4 to 11.3, see [below](#gnu-octave))
- A Fortran compiler (`gfortran` or Intel Fortran `ifx`/`ifort`)
- [Meson](https://mesonbuild.com/) (>= 0.56) and [Ninja](https://ninja-build.org/)

## Getting the source code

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
meson setup build -Dmatlab_root=/path/to/MATLAB/R2025b --prefix $(pwd)
meson compile -C build
meson install -C build
```

### GNU Octave

To build the MEX files for Octave instead of MATLAB, use the option `octave`:

```bash
meson setup build -Doctave=true --prefix $(pwd)
meson compile -C build
meson install -C build
```

This requires `mkoctfile` (in the package `octave-dev` or `octave-devel` of some
Linux distributions), `octave-cli` and a C compiler. The first `mkoctfile` in the
path determines the Octave version. The functions are then used as in MATLAB.

### Build options

| Option           | Default  | Description                              |
|------------------|----------|------------------------------------------|
| `matlab_root`    | *(required for MATLAB)* | Path to the MATLAB installation |
| `octave`         | `false`  | Build the MEX files for GNU Octave instead of MATLAB |
| `static_runtime` | `false`  | Embed the GCC runtime in the MEX files (macOS and Windows), so that they work on machines without `gfortran` |

### Continuous integration

The GitHub Actions workflow `.github/workflows/mex.yml` builds and tests the
MEX files on Linux (x86-64), Windows (x86-64) and macOS (Apple Silicon and
Intel). The `matlab/` folder with the compiled MEX files can be downloaded, for
each platform, from the artifacts of a workflow run.

It calls the workflow `.github/workflows/octave.yml`, which does the same for GNU
Octave, except on Intel Macs, and tests the distributed files with several versions
of Octave.

To publish a release, set the version in `meson.build` and `CITATION.cff`, then
push the corresponding tag to GitHub (*e.g.* `v1.0`). The release is created
only if the tests pass on all the platforms.

## Running the tests

From the command line (after building and installing):

```bash
meson test -C build
```

Or from MATLAB:

```matlab
addpath matlab test
test_all
```

Both methods run the same five test scripts:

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
│       └── HOMPACK90.f  Core algorithms and modules
├── meson.build          Meson build system
├── meson_options.txt    Build options
├── src/                 MEX gateway sources
│   ├── mex_api.f08      Fortran 2008 MEX API bindings
│   ├── octave.*         MATLAB symbols and exports for GNU Octave
│   ├── gateway_*.f08    MEX entry points
│   └── callback*.f08    MATLAB↔Fortran callback layer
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
released under the [MIT License](LICENSE). The Fortran source code in the `f90/` submodule is copyright ACM and
distributed under the
[ACM Software License Agreement](f90/LICENSE), which only allows noncommercial
use. The compiled MEX files contain HOMPACK90, hence this restriction also
applies to them.

## Citing

If you use this software in your research, please cite it (see
[CITATION.cff](CITATION.cff), or the "Cite this repository" button on GitHub),
as well as the article describing HOMPACK90 (see below).

## References

Watson, L. T., Sosonkina, M., Melville, R. C., Morgan, A. P., and Walker, H. F.
*Algorithm 777: HOMPACK90: A Suite of Fortran 90 Codes for Globally Convergent
Homotopy Algorithms.* ACM Trans. Math. Softw. 23(4), 514--549, 1997.
[doi:10.1145/279232.279235](https://doi.org/10.1145/279232.279235)
