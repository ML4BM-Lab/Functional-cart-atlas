# Environment manifests and source-build compatibility

This directory contains dependency manifests and source-build compatibility notes.
For ready-to-use environments, see the [Docker guide](../docker/README.md).

## Dependency files

`marg` identifies Margaret; `roci` identifies Rocinante. Select the profile using
the analysis script’s `# Machine:` header.

The [Rocinante](roci/Full/) and [Margaret](marg/Full/) `Full/` directories
describe the broad analysis environments, including packages omitted from
the Docker images.

| File in `Full/` | Purpose |
|---|---|
| `requirements.txt` | Broad pinned set of pip-managed Python packages. |
| `renv.lock` | Broad R package set, including source records and the R and Bioconductor versions. |
| `profile.json` | Interpreter and platform details, system-provided Python distributions, R library selection and references to auxiliary bridges. |

`Full/` documents package versions and runtime details; use the published Docker
images for ready-to-use environments.

Each `Docker/` directory contains the reduced build inputs for the analysis
and validation workflows covered by its images:

| File | Purpose |
|---|---|
| `requirements.runtime.txt` | Pinned Python analysis packages and their runtime dependencies. |
| `renv.runtime.lock` | Pinned R analysis packages and their runtime dependencies. |
| `requirements.r-reticulate.txt` | Separate Python dependencies used through reticulate by the R environment. |

Margaret additionally provides `marg/Docker/renv.python-bridge.lock`, containing
the R dependencies used through rpy2 by its Python environment.

The Dockerfiles use these reduced inputs, not `Full/`. Shared packages use
the same pins within a runtime profile. Auxiliary bridges are separate
components with their own interpreters and dependencies.

Both Python analysis environments use Python **3.8.10**. The Python interpreter
embedded through reticulate is a separate component, described below.

## Verified source-build configuration

Selected components were compiled from source and functionally tested inside an
isolated **Ubuntu 24.04, Linux x86_64** container with **GCC/G++/GFortran 15.3.0**
and **glibc 2.39** (`2.39-0ubuntu8.9`).

| Package | Margaret: R 4.1.3 / Bioconductor 3.14 | Rocinante: R 4.5.1 / Bioconductor 3.21 | Manual adjustment needed for Margaret |
|---|---|---|---|
| locfit | 1.5-9.8 | 1.5-9.12 | GNU17 |
| systemfonts | 1.0.4 | 1.2.3 | Include `cstdint` in C++ compilation only |
| readxl | 1.4.3 | 1.4.5 | Include `cstdint` in C++ compilation only |
| Rgraphviz | 2.38.0 | 2.52.0 | GNU17 and explicit `-lmvec` |
| reticulate | 1.31 | 1.42.0 | No package compilation adjustment |

All listed combinations passed their targeted functional checks. Rocinante did
not require the manual Margaret adjustments; R 4.5.1 selected GNU17 automatically
where requested by the packages.

Build prerequisites include `make`, `pkg-config`, matching compiler runtimes,
and development libraries for R and the selected packages, including readline,
PCRE2, curl, compression libraries, BLAS/LAPACK, ICU, fontconfig and FreeType.
DejaVu fonts were used for the font checks. Python requires a matching shared
library and its build dependencies. The Dockerfile builder stages list
additional dependencies for the full environments.

## Compiler and runtime-library selection

Inside the experimental container, upstream GCC 15.3.0 sources were built using
Ubuntu’s GCC 13. From a separate build directory, the recorded configuration and
build commands were:

```bash
/absolute/path/to/gcc-15.3.0/configure \
  --prefix=/opt/gcc-15.3.0 \
  --enable-languages=c,c++,fortran \
  --disable-multilib \
  --disable-nls \
  --disable-bootstrap

make -j4
make -j4 install
```

Building GCC also used the GMP, MPFR, MPC and ISL development libraries,
together with Bison, Flex and Texinfo.

The following Dockerfile environment selected the installed compilers and made
their matching runtime libraries discoverable:

```dockerfile
ENV PATH=/opt/gcc-15.3.0/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin \
    LD_LIBRARY_PATH=/opt/gcc-15.3.0/lib64
```

Subsequent builds invoked `gcc`, `g++` and `gfortran` through this `PATH`. Their
versions and the unchanged glibc version were checked using:

```bash
gcc --version
g++ --version
gfortran --version
getconf GNU_LIBC_VERSION
```

Source paths in the examples are placeholders; `/opt/gcc-15.3.0` is the
toolchain installation prefix used in the container.

## Margaret package-local adjustments

Use the exact source versions above and install their mandatory dependencies
at the locked versions first. Start each attempt from clean sources, excluding
any precompiled objects or libraries shipped in the archive or left by previous
attempts. Rgraphviz was tested with its bundled Graphviz.

Keep each package’s overrides in a separate temporary Makevars file.

For **locfit**:

```makefile
CFLAGS += -std=gnu17
```

For **systemfonts** and **readxl**, use a separate file for each package
containing:

```makefile
CXXFLAGS += -include cstdint
CXX11FLAGS += -include cstdint
CXX14FLAGS += -include cstdint
CXX17FLAGS += -include cstdint
```

Do not put this inclusion in `CPPFLAGS` or `CFLAGS`: readxl also compiles C
sources.

For **Rgraphviz**:

```makefile
CFLAGS += -std=gnu17
PKG_LIBS += -lmvec
```

GNU17 alone resolved its C23 compilation errors, but package loading still
failed with `undefined symbol: _ZGVbN2v_sin`. Explicitly linking the existing
system `libmvec` resolved that failure.

The verified installation invocation is shown below with portable placeholder
paths:

```bash
R_MAKEVARS_USER=/absolute/path/to/package.Makevars \
R_MAKEVARS_SITE=/dev/null \
R_LIBS_USER=/absolute/path/to/R-library:/absolute/path/to/pinned-dependencies \
MAKEFLAGS=-j4 \
/absolute/path/to/R-4.1.3-install/bin/R CMD INSTALL --no-multiarch \
  --library=/absolute/path/to/R-library \
  /absolute/path/to/clean/package-source
```

Apply these overrides only to the relevant installation command, not globally
to other packages or profiles.

## Building R 4.1.3 with this toolchain

Two additional adjustments were necessary for R 4.1.3 itself:

1. Its original libcurl check rejects major versions above 7. With Ubuntu
   24.04’s libcurl 8.5.0, change only the `LIBCURL_VERSION_MAJOR > 7` branch
   from `exit(1);` to `exit(0);` in both `m4/R.m4` and the generated `configure`.
   Retain the remaining checks.
2. Compile the R core using GNU17 to avoid its C23 incompatibilities.

From a separate build directory, the verified commands were:

```bash
/absolute/path/to/R-4.1.3/configure \
  --prefix=/absolute/path/to/R-4.1.3-install \
  --enable-R-shlib \
  --without-recommended-packages \
  --with-x=no \
  --with-blas \
  --with-lapack

make -j4 'CFLAGS=-g -O2 -std=gnu17'
make -j4 'CFLAGS=-g -O2 -std=gnu17' install
```

The GNU17 override was supplied to `make`, not exported globally or added to
the installed package configuration. Installed R retained its default
`CFLAGS=-g -O2`; package-specific adjustments remained separate. R 4.5.1 did
not require these core changes.

## Python selection for reticulate

The verified combinations were:

| Profile | reticulate | Embedded Python |
|---|---|---|
| Margaret | 1.31 | 3.8.10 |
| Rocinante | 1.42.0 | 3.12.3 |

These are verified versions, not evidence that reticulate universally requires
those exact Python patch releases. The repository’s Docker smoke tests enforce
exact patch versions to **verify the recorded runtime versions**. Other patch
releases were not evaluated.

Install the profile’s `requirements.r-reticulate.txt` into a dedicated Python
environment. Select its interpreter before starting R or initializing Python:

```bash
export RETICULATE_PYTHON=/absolute/path/to/venv/bin/python
export RETICULATE_USE_MANAGED_VENV=no
```

The matching `libpython` must exist and be discoverable. Python 3.8.10 was built
from unmodified sources using `--enable-shared --with-ensurepip=install`;
Python 3.12.3 and its matching shared library were supplied by Ubuntu.

For a custom Python installation, prepend its library directory before
starting R, preserving the compiler-library path:

```bash
export LD_LIBRARY_PATH="/absolute/path/to/python-prefix/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
```

Use `reticulate::py_config()` to confirm that `python` and `libpython` refer to
the intended installation.

## Validation scope

Functional checks covered locfit predictions, font resolution and glyph
metrics, XLS/XLSX contents, graph layout and PDF rendering, and reticulate
operations using NumPy/SciPy and the real demo’s AnnData/counts.

This validates source compilation and targeted functionality of the examined
components and their mandatory dependencies **inside the experimental
container**. It does not establish a verified host-native installation, a
complete reconstruction of all four environments, or end-to-end reproduction
of the analyses. Existing Docker smoke-test coverage is documented
[separately](../docker/smoke-tests/README.md).
