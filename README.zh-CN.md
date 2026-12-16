# MagneticTB

[English](README.md) | 简体中文

MagneticTB 根据晶体对称性和 Wyckoff 位置上的局域轨道构造紧束缚哈密顿量，支持磁空间群、非磁空间群和自旋空间群。

可任选以下一个版本：

- [`Mathematica/`](Mathematica/)：Wolfram Language 程序包、磁对称性数据、英文和简体中文文档以及示例 Notebook。
- [`Python-Rust-Web/`](Python-Rust-Web/)：Rust 计算核心、Python API、Web 界面、运行时数据和用户文档。

## 安装

### Mathematica

MagneticTB `2.0.10` 需要 Wolfram Language 12.1 或更高版本。

从 Release 资源中下载 `MagneticTB-2.0.10.paclet`，然后在 Mathematica 内核中使用绝对路径安装：

```wl
PacletInstall["/absolute/path/to/MagneticTB-2.0.10.paclet"]
```

安装完成后重启 Mathematica，载入程序包：

```wl
Needs["MagneticTB`"]
```

在 **帮助 > Wolfram 文档** 中搜索 `MagneticTB`，打开指南、教程和示例。也可以直接搜索 `init`、`initfromrep` 或 `symham` 查看函数帮助。

更新、卸载、文档和示例的详细说明参见 [Mathematica README](Mathematica/README.zh-CN.md)。

### Python + Rust + Web

使用 `pip install magnetictb` 从 [PyPI](https://pypi.org/project/magnetictb/) 安装。安装包内含编译好的 Rust 核心和 Web 界面，支持 macOS（Apple Silicon）、Windows（x86-64）和 Linux（x86-64）上的 CPython 3.9 及以上版本。

在 macOS、Linux 或 WSL 中使用 `venv`：

```sh
python3 -m venv .venv
.venv/bin/python -m pip install magnetictb
.venv/bin/magnetictb-web
```

在 Windows PowerShell 中使用 `venv`：

```powershell
py -3 -m venv .venv
.venv\Scripts\python.exe -m pip install magnetictb
.venv\Scripts\magnetictb-web.exe
```

使用 Conda（推荐）。Windows 用户可打开 Anaconda Prompt 或 Miniforge Prompt：

```sh
conda create -n magnetictb --override-channels -c conda-forge python=3.12 pip
conda activate magnetictb
python -m pip install magnetictb
magnetictb-web
```

在浏览器中打开 <http://127.0.0.1:8000/>，也可查看 [API 文档](http://127.0.0.1:8000/api/docs)。按 `Ctrl+C` 停止服务。

如需手动安装，可从 [GitHub Releases](https://github.com/zhangzeyingvv/MagneticTB/releases/tag/python-v0.2.0) 下载对应平台的 `.whl` 文件，将上述 `pip install` 命令中的 `magnetictb` 替换为该文件的路径。

建模流程、API、精确输入和示例参见 [Python/Rust/Web 中文 README](Python-Rust-Web/README.zh-CN.md) 和 [Web 帮助中心](Python-Rust-Web/docs/user-guide/web/index.html)。

## 功能

- 构造受对称性约束的紧束缚哈密顿量。
- 使用磁空间群、非磁空间群和自旋空间群的对称性数据。
- 获得对称操作的矩阵表示。
- 按键层生成实空间和动量空间哈密顿量。
- 处理和分析能带结构及相关模型性质。

## 示例与文档

- Mathematica 示例：[`Mathematica/Examples/`](Mathematica/Examples/)
- Mathematica 双语帮助：[`Mathematica/Documentation/`](Mathematica/Documentation/)
- Python/Rust Web 帮助：[`Python-Rust-Web/docs/user-guide/web/`](Python-Rust-Web/docs/user-guide/web/index.html)

## 版本说明

### Python/Rust 0.2.0（2026-12-16）

- 首次在 [PyPI](https://pypi.org/project/magnetictb/0.2.0/) 发布 MagneticTB。
- `symham` 默认使用 `SparseIncremental` 精确求解。通过稀疏存储约束矩阵和优化矩阵运算，降低了多轨道模型的哈密顿量构造开销（[#9](https://github.com/zhangzeyingvv/MagneticTB/pull/9)、[#10](https://github.com/zhangzeyingvv/MagneticTB/pull/10)、[#11](https://github.com/zhangzeyingvv/MagneticTB/pull/11)）。
- 新增精确虚数单位 `I`。执行 `from magnetictb import I` 后，可直接输入 `-I`、`2*I` 和 `1+I` 等表达式。
- `symham` 新增 `KernelMethod="NumericalReconstruction"`，用于数值重构和验证哈密顿量的参数基。
- 修复斜晶格中键位移的笛卡尔坐标计算错误。

### Python/Rust 0.1.0（2026-08-18）

- 加入 Rust 计算核心、Python API 和本地 Web 界面。

### Mathematica 2.0.10（2026-08-17）

- 扩充英文和简体中文文档、教程及快速入门材料。
- 加入实空间哈密顿量、薄片、表面格林函数、Berry 几何、Wilson loop、晶体、Brillouin 区和 k 路径工具，并改进能带可视化。

### Mathematica 2.0.0（2026-03-15）

- 利用线性代数和群表示论重写核心算法。
- 加入诱导表示模式，现在可以构造最小紧束缚模型。
- 加入 `initfromrep`，可用位点对称群的表示矩阵代替基函数，直接构造紧束缚模型。
- 正式支持自旋空间群（SSG），包括 collinear、coplanar 和 non-coplanar 情形。
- 为 `symham` 加入分圆域精确零空间 `KernelMethod`。

### Mathematica 1.06（2025-12-11）

- 加入自旋空间群的测试支持。
- 加入磁空间群 Wyckoff 位置显示，以及磁性层群和杆群的对称操作数据。

### Mathematica 1.05（2024-12-04）

- 修复 `hop` 中的一个错误。
- 加入 `readHR`，用于导入 `wannier90_hr.dat` 文件。

### Mathematica 1.04（2024-06-21）

- 为 `symham` 加入 `CartesianCoordinates` 选项。
- 加入 `banddata`，用于生成 `band.dat` 文件。

### Mathematica 1.03（2023-02-17）

- 加入自动寻找空间群生成元的贪心算法，显著提高计算效率。

### Mathematica 1.02b（2023-02-14）

- 加入手工获得紧束缚参数的示例。
- 加入英文手册。

### Mathematica 1.02（2022-12-01）

- 使用可选的 `SpaceGroupIrep` 和 `MSGCorep` 程序包加入紧束缚能带余表示计算。
- 加入 `getMSGElemFromMSGCorep` 和 `getTBBandCorep`。

### Mathematica 1.01（2022-07-22）

- 修复自动酉化偶尔导致基函数顺序改变的问题。

### Mathematica 1.00c

- 加入中文手册。
- 修复单斜晶格矢量显示。

### Mathematica 1.00b

- 加入双磁空间群中电荷为 4 的 Weyl 点示例。

## 引用

如果 MagneticTB 对你的研究有帮助，请引用：

Z. Zhang, Z.-M. Yu, G.-B. Liu, and Y. Yao, “MagneticTB: A package for tight-binding model of magnetic and nonmagnetic materials,” *Computer Physics Communications* **270**, 108153 (2022).

- [期刊论文](https://www.sciencedirect.com/science/article/abs/pii/S0010465521002654)
- [arXiv:2105.09504](https://arxiv.org/abs/2105.09504)

## 许可证

MagneticTB 采用 GNU 通用公共许可证第 3 版（仅限该版本，
`GPL-3.0-only`）。详情见 [LICENSE](LICENSE)。

Copyright (C) 2021-2026 Zhang Zeying。
