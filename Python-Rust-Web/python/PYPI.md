# MagneticTB

MagneticTB constructs tight-binding Hamiltonians from crystal symmetry,
Wyckoff positions, and local orbitals. It finds the independent onsite and
hopping parameters allowed by symmetry, shell by shell.

Use the Python API in a script or notebook, or explore models and plot band
structures in a local web browser. The Python package includes the compiled
Rust core and runs independently of Mathematica.

[Documentation](https://github.com/zhangzeyingvv/MagneticTB/blob/main/Python-Rust-Web/README.md)
| [中文文档](https://github.com/zhangzeyingvv/MagneticTB/blob/main/Python-Rust-Web/README.zh-CN.md)
| [GitHub](https://github.com/zhangzeyingvv/MagneticTB)

## Installation

Prebuilt wheels are available for CPython 3.9+ on macOS (Apple Silicon),
Linux (x86-64), and Windows (x86-64).

```sh
python -m pip install magnetictb
```

To use the web interface, run `magnetictb-web` in the same environment
and open <http://127.0.0.1:8000/> in your browser.

## Example: graphene

Start with one `pz` orbital per carbon atom. Supply one carbon position and
the symmetry operations of the gray group of space group 191. MagneticTB
generates the second site by symmetry.

```python
from fractions import Fraction
from magnetictb import gray, init, msgop, sqrt, symham

half, third = Fraction(1, 2), Fraction(1, 3)
init(
    lattice=((1, 0, 0), (-half, sqrt(3) * half, 0), (0, 0, 3)),
    wyckoffposition=(((third, 2 * third, 0), (0, 0, 0)),),
    symminformation=msgop(gray[191]),
    basis_functions=(("pz",),),
    initial_bond_shells=2,
)

print(symham(1))  # Onsite terms
print(symham(2))  # Nearest-neighbor hopping
```

Each call returns a 2 × 2 matrix. The two sites share the onsite energy `e1`,
and the three nearest-neighbor bonds from each site share one hopping
parameter `t1`.

## Supported symmetries

MagneticTB supports ordinary and magnetic space groups, as well as spin-space
groups for collinear, coplanar, and non-coplanar magnetic order. Use `init`
to specify local orbitals or `initfromrep` to supply representation matrices
directly. The induced-representation mode builds models from site-symmetry
representations.

## Citation

Z. Zhang, Z.-M. Yu, G.-B. Liu, and Y. Yao,
[MagneticTB: A package for tight-binding model of magnetic and nonmagnetic materials](https://www.sciencedirect.com/science/article/abs/pii/S0010465521002654),
*Computer Physics Communications* **270**, 108153 (2022).
[arXiv:2105.09504](https://arxiv.org/abs/2105.09504)
