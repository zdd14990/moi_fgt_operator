# MOI-FGT Adaptive Heat Propagation Operator (`moi_fgt_operator`)

二维自适应目标裁剪镜像快速高斯变换（Target-Clipped Method-of-Images Fast Gauss Transform, MOI-FGT）无源热传播算子。在单位正方形物理域 $[0,1)^2$（水平 $x$ 方向 $1$-周期，上下壁 $z=0,1$ 齐次 Dirichlet 零边界）上单步精确传播标量热方程

$$
\partial_t u = d\,\Delta u, \qquad u(x+1,z,t)=u(x,z,t), \qquad u(x,0,t)=u(x,1,t)=0.
$$

本仓库完全自包含，**无任何外部库或同级目录依赖**（内置完整的自适应体 FGT 内核与参考 BLAS/LAPACK Fortran 源码），仅需 `gfortran` 与 `make` 即可在 **macOS**、**Windows** 和 **Linux** 上直接编译与验证。

---

## 核心特性

- **单次自适应选树（`ifnewtree=1`）与目标裁剪（`MOI_CLIP`）**：保留整个 $[0,2)^2$ 奇延拓域的镜像源分布以确保跨边界热通量与加密判据严格一致，但仅在第一象限 $[0,1]^2$ 物理目标叶及必要祖先节点上执行局部展开求值与近场直接作用，镜像叶的势与 Chebyshev 系数按精确奇偶符号恢复。
- **跨周期接缝与壁面 2:1 平衡四叉树**：物理叶节点采用 $8\times 8$ 第一类 Chebyshev 节点（水平索引变化最快），输出树与场数组可直接作为下一步传播输入，支持自由耗散粗化直至单根物理叶及局部多波加密（`extra_levels` / `clamp_level`）。
- **零外部依赖纯 Fortran 构建**：移除平台特定的链接器包装符号，全部源码由 Fortran 77/2018 构成。

---

## 跨平台构建与测试（macOS / Windows / Linux）

### 1. 环境准备

- **macOS（Apple Silicon / Intel）**：安装 Xcode Command Line Tools（自带 `make` 与 `ar`）及 Homebrew GCC：
  ```bash
  brew install gcc
  ```
- **Windows（MSYS2 UCRT64 / MinGW-w64）**：安装 `gfortran` 与 `mingw32-make`（或任意 GNU `make`）。若 MSYS2 安装在默认路径 `C:/msys64/ucrt64/bin`，`Makefile` 会自动识别并注入工具链路径；若安装在其他位置，可通过 `MOI_TOOLCHAIN=D:/path/to/bin` 或将 `gfortran` 加入 `PATH` 指定。
- **Linux**：安装 `gfortran`、`make`、`binutils`（如 `sudo apt install gfortran make binutils`）。

### 2. 编译与自检命令

在仓库根目录执行（Windows PowerShell / `cmd.exe` 下若使用 MinGW Make，将 `make` 替换为 `mingw32-make`）：

```bash
# 并行编译静态库 build/libmoi_heat.a 与全部测试驱动
make -j4

# 运行完整测试套件（耗散粗化链、MOI_FULL/MOI_CLIP 机器精度一致性、契约防呆负例与回归基准）
make test

# 使用 -O0 -g -fcheck=all 全量数组越界与运行期严检模式编译并验证
make check

# 清理构建产物
make clean
```

支持覆盖编译器变量，例如 macOS 指定特定版本 `make FC=gfortran-14 -j4`，或 Windows 指定工具链目录 `mingw32-make MOI_TOOLCHAIN=C:/msys64/mingw64/bin -j4`。

---

## Fortran 调用接口

链接 `build/libmoi_heat.a` 并在编译时添加模块搜索路径 `-Ibuild/obj`：

```fortran
use moi_adaptive, only: adaptive_heat, adaptive_stats, MOI_FULL, MOI_CLIP, UNIT_PERIODIC, &
    ADAPTIVE_OK, ADAPTIVE_BAD_ARG, ADAPTIVE_CAPACITY, ADAPTIVE_BAD_TREE
use moi_heat, only: qtree, rk

type(qtree) :: src, out
type(adaptive_stats) :: stats
real(rk), allocatable :: v(:,:), u(:,:)
integer :: status

! src: 合法且满足 2:1 平衡（含 x 周期接缝与对角邻接）的输入物理四叉树
! v(64, src%nbox): 物理叶节点上的有限初值（8x8 第一类 Chebyshev 节点）
call adaptive_heat(src, v, d, dt, eps, MOI_CLIP, out, u, status, &
    q=stats, max_boxes=cap_limit, extra_levels=1, clamp_level=.false.)
```

### 参数与返回码说明

- `d > 0`（扩散系数），`dt > 0`（时间步长），`1e-15 <= eps < 1`（FGT 内核与自适应选树容差）。
- `route`：
  - `MOI_CLIP (3)`：目标裁剪奇延拓热算子（推荐生产路径）；
  - `MOI_FULL (1)`：全 $2\times 2$ 域求值对照路径；
  - `UNIT_PERIODIC (4)`：$[0,1)^2$ 双周期参考路径（上下边界非零温壁）。
- `extra_levels`（可选，默认 `1`，要求 $\ge 0$）：单步允许相对输入最深层继续加密的最大层数（底层近场跨层细化单步最多支持 6 波 `mrefinelev <= 6`）；`clamp_level=.true.` 时在触及层高上限处截断加密而非返回容量不足。
- `max_boxes`（可选）：显式指定扩展四叉树工作区最大盒容量上限。
- `status`：`ADAPTIVE_OK (0)` 成功；`ADAPTIVE_BAD_ARG (1)` 非法参数/非平衡输入树/非有限初值；`ADAPTIVE_CAPACITY (2)` 层高或盒容量不足；`ADAPTIVE_BAD_TREE (3)` 内部树拓扑异常。

---

## 目录结构

```text
moi_fgt_operator/
├── Makefile                    # 跨平台构建脚本（支持 macOS / Windows / Linux）
├── README.md                   # 说明文档与 API 手册
├── src/
│   ├── moi_cheb.f90            # 8 点第一类 Chebyshev 节点、变换矩阵与谱尾估计
│   ├── moi_tree.f90            # [0,1)^2 周期-壁面物理四叉树、2:1 平衡与采样求值
│   ├── moi_map.f90             # 物理树到 [0,2)^2 奇延拓 BoxFGT 树的映射与奇偶恢复
│   ├── moi_heat.f90            # 固定树热核传播封装
│   ├── moi_outer_probe.f90     # 外层迭代自适应探针对照实现
│   ├── moi_adaptive.f90        # 单次调用自适应热传播主接口（adaptive_heat）
│   └── moi_native.f90          # 下游兼容别名模块（native_heat）
├── tests/
│   ├── adversarial_stress.f90  # 多步耗散粗化至单根叶、跨接缝、参数域与容量压力自检
│   ├── adaptive_chain.f90      # 契约防呆负例拒绝测试与非均匀两步链式驱动
│   ├── adaptive_driver.f90     # 单步多工况探测驱动
│   ├── driver.f90              # 外层探针与全量/裁剪拓扑及边界迹回归验证
│   ├── native_driver.f90       # 兼容接口单步驱动
│   └── native_chain.f90        # 兼容接口链式驱动
└── vendor/
    ├── fgt/src/bfgt/           # 二维体 BoxFGT 与目标裁剪内核（boxfgt / boxfgt_target）
    ├── fgt/src/common/         # FGT 树结构、平面波展开、张量积与内嵌参考 BLAS/LAPACK
    └── platform/               # 纯 Fortran BLAS 符号桥接与内核工作量审计计数器
```
