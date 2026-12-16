# MagneticTB

English | [简体中文](README.zh-CN.md)

MagneticTB constructs tight-binding Hamiltonians from crystal symmetry and
local orbitals at Wyckoff positions. It supports magnetic space groups,
nonmagnetic space groups, and spin-space groups.

Choose either version:

- [`Mathematica/`](Mathematica/): the Wolfram Language package, magnetic
  symmetry data, English and Simplified Chinese documentation, and example
  notebooks.
- [`Python-Rust-Web/`](Python-Rust-Web/): the Rust computational core, Python
  API, Web interface, runtime data, and user documentation.

## Installation

### Mathematica

MagneticTB `2.0.10` requires Wolfram Language 12.1 or later.

Download `MagneticTB-2.0.10.paclet` from the release assets, then install it in
a Mathematica kernel using its absolute path:

```wl
PacletInstall["/absolute/path/to/MagneticTB-2.0.10.paclet"]
```

Restart Mathematica and load the package:

```wl
Needs["MagneticTB`"]
```

Choose **Help > Wolfram Documentation** and search for `MagneticTB` to open
the guide, tutorials, and examples. Search for `init`, `initfromrep`, or
`symham` to open a function's reference page.

See the [Mathematica README](Mathematica/README.md) for updating, uninstalling,
documentation, and examples.

### Python + Rust + Web

Install [MagneticTB from PyPI](https://pypi.org/project/magnetictb/) with
`pip install magnetictb`. The wheels include the compiled Rust core and the
Web interface for CPython 3.9+ on macOS (Apple Silicon), Windows (x86-64),
and Linux (x86-64).

Using `venv` on macOS, Linux, or WSL:

```sh
python3 -m venv .venv
.venv/bin/python -m pip install magnetictb
.venv/bin/magnetictb-web
```

Using `venv` in Windows PowerShell:

```powershell
py -3 -m venv .venv
.venv\Scripts\python.exe -m pip install magnetictb
.venv\Scripts\magnetictb-web.exe
```

Using Conda (recommended). On Windows, open Anaconda Prompt or Miniforge Prompt:

```sh
conda create -n magnetictb --override-channels -c conda-forge python=3.12 pip
conda activate magnetictb
python -m pip install magnetictb
magnetictb-web
```

Open <http://127.0.0.1:8000/> in a browser. The [API documentation](http://127.0.0.1:8000/api/docs)
is available on the same server. Press `Ctrl+C` to stop it.

For a manual installation, download the wheel for your platform from
[GitHub Releases](https://github.com/zhangzeyingvv/MagneticTB/releases/tag/python-v0.2.0)
and replace `magnetictb` in the `pip install` command with the path to the `.whl` file.

See the [Python/Rust/Web README](Python-Rust-Web/README.md) and the
[Web help center](Python-Rust-Web/docs/user-guide/web/index.html) for the
modeling workflow, API, exact inputs, and examples.

## Capabilities

- Construct symmetry-constrained tight-binding Hamiltonians.
- Work with magnetic, nonmagnetic, and spin-space-group symmetry data.
- Obtain matrix representations of symmetry operations.
- Generate real-space and momentum-space Hamiltonians by bond shell.
- Manipulate and analyze band structures and related model properties.

## Examples and documentation

- Mathematica examples: [`Mathematica/Examples/`](Mathematica/Examples/)
- Mathematica bilingual help: [`Mathematica/Documentation/`](Mathematica/Documentation/)
- Python/Rust Web help: [`Python-Rust-Web/docs/user-guide/web/`](Python-Rust-Web/docs/user-guide/web/index.html)

## Release Notes

### Python/Rust 0.2.0 (2026-12-16)

- Published the first [MagneticTB release on PyPI](https://pypi.org/project/magnetictb/0.2.0/).
- Made `SparseIncremental` the default exact solver for `symham`. Sparse
  constraint matrices and more efficient matrix operations reduce the cost
  of constructing multi-orbital Hamiltonians ([#9](https://github.com/zhangzeyingvv/MagneticTB/pull/9),
  [#10](https://github.com/zhangzeyingvv/MagneticTB/pull/10), [#11](https://github.com/zhangzeyingvv/MagneticTB/pull/11)).
- Added the exact imaginary unit `I`. Use `from magnetictb import I` to
  enter expressions such as `-I`, `2*I`, and `1+I`.
- Added `KernelMethod="NumericalReconstruction"` to `symham` for numerical
  reconstruction and validation of the Hamiltonian parameter basis.
- Fixed Cartesian bond displacement calculations for oblique lattices.

### Python/Rust 0.1.0 (2026-08-18)

- Added the Rust computational core, Python API, and local Web interface.

### Mathematica 2.0.10 (2026-08-17)

- Expanded the English and Simplified Chinese documentation, tutorials, and
  quick-start material.
- Added real-space Hamiltonian, slab, surface Green-function, Berry geometry,
  Wilson-loop, crystal, Brillouin-zone, and k-path tools, Improved band visualization.

### Mathematica 2.0.0  (2026-03-15)

- Rewrote the core algorithms using linear algebra and group
  representation theory.
- Added the induced-representation mode, enabling construction of minimal
  tight-binding models.
- Added `initfromrep` to construct tight-binding models using site-symmetry
  group representation matrices as input in place of basis functions.
- Added full support for spin-space groups (SSGs), including collinear,
  coplanar, and non-coplanar cases.
- Added the cyclotomic exact null-space kernel as a `KernelMethod` available to
  `symham`.

### Mathematica 1.06 (2025-12-11)

- Added beta support for spin-space groups.
- Added magnetic-space-group Wyckoff-position display and symmetry-operation
  data for magnetic layer and rod groups.

### Mathematica 1.05 (2024-12-04)

- Fixed a bug in `hop`.
- Added `readHR` for importing `wannier90_hr.dat` files.

### Mathematica 1.04 (2024-06-21)

- Added the `CartesianCoordinates` option to `symham`.
- Added `banddata` for generating `band.dat` files.

### Mathematica 1.03 (2023-02-17)

- Added a greedy algorithm for automatically finding space-group generators,
  significantly improving computational efficiency.

### Mathematica 1.02b (2023-02-14)

- Added an example showing how to obtain tight-binding parameters by hand.
- Added the English manual.

### Mathematica 1.02 (2022-12-01)

- Added tight-binding band co-representation calculations using the optional
  `SpaceGroupIrep` and `MSGCorep` packages.
- Added `getMSGElemFromMSGCorep` and `getTBBandCorep`.

### Mathematica 1.01 (2022-07-22)

- Fixed a rare basis-function ordering change caused by automatic
  unitarization.

### Mathematica 1.00c

- Added the Chinese manual.
- Fixed monoclinic lattice-vector display.

### Mathematica 1.00b

- Added the charge-4 Weyl-point example for double magnetic space groups.

## Citation

If MagneticTB is useful in your research, please cite:

Z. Zhang, Z.-M. Yu, G.-B. Liu, and Y. Yao, “MagneticTB: A package for
tight-binding model of magnetic and nonmagnetic materials,” *Computer Physics
Communications* **270**, 108153 (2022).

- [Journal article](https://www.sciencedirect.com/science/article/abs/pii/S0010465521002654)
- [arXiv:2105.09504](https://arxiv.org/abs/2105.09504)

## License

MagneticTB is licensed under the GNU General Public License version 3 only
(`GPL-3.0-only`). See [LICENSE](LICENSE).

Copyright (C) 2021-2026 Zhang Zeying.
