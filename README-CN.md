# Mini 原子分子物理

一套**从零构建、零依赖的纯C语言实现**，覆盖大学层次的原子、分子与光学（AMO）物理学。每个子模块对标MIT（及其他顶尖大学）课程，将 Bransden & Joachain、Pethick & Smith、Szabo & Ostlund 等教材中的方程式转化为第一性原理的可执行C语言仿真。

## 子模块

| 子模块 | 主题 | 对标课程 |
|--------|------|----------|
| [mini-atomic-structure](mini-atomic-structure/) | 类氢原子（Bohr、Schrodinger 解）、多电子原子（Hartree-Fock、光谱项）、精细/超精细结构、辐射跃迁、Zeeman/Stark 效应、Thomas-Fermi 模型、量子亏损理论 | MIT 8.421/8.422 |
| [mini-bose-einstein](mini-bose-einstein/) | BEC 序参量、临界温度、Gross-Pitaevskii 方程、Bogoliubov 理论、涡旋动力学、光晶格、散射长度、凝聚体热力学 | MIT 8.421/8.422 |
| [mini-cold-atom](mini-cold-atom/) | 激光冷却（Doppler、亚Doppler、Sisyphus）、磁光阱（MOT）、磁阱、光偶极阱、冷碰撞、Feshbach 共振、量子气体 | MIT 8.421/8.422 |
| [mini-collision-dynamics](mini-collision-dynamics/) | 经典散射（Rutherford、刚球）、量子散射（分波法、相移、S 矩阵）、共振散射、分子碰撞（反应、非弹性、输运） | MIT 8.421/8.422 |
| [mini-molecular-structure](mini-molecular-structure/) | 分子几何、点群对称性、Huckel 分子轨道理论、势能面、几何优化、振动分析、转动-振动光谱 | MIT 8.421/8.422 |
| [mini-quantum-chemistry](mini-quantum-chemistry/) | 高斯基组、Hartree-Fock（RHF/UHF/ROHF）、后HF关联方法（MP2、CI、CC）、DFT（LDA、GGA、B3LYP）、电子积分、DIIS 收敛加速 | MIT 8.421、Stanford PHYSICS 230、Caltech Ph 230 |
| [mini-spectroscopy](mini-spectroscopy/) | 原子/分子光谱、选择定则、荧光光谱、拉曼光谱、电子振动耦合、Zeeman/Stark 光谱学、光-物质相互作用 | MIT 8.421/8.422 |
| [mini-ultrafast-dynamics](mini-ultrafast-dynamics/) | 飞秒/阿秒动力学、TDSE 求解器（分裂算符法、Chebyshev、Lanczos）、泵浦-探测光谱、高次谐波产生、相干控制、非绝热跃迁 | MIT 8.421/8.422 |

## 设计理念

- **零外部依赖** — 纯 C（C99/C11），仅使用 `libc` 和 `libm`
- **独立子模块** — 每个子模块拥有自己的 `Makefile`、`include/`、`src/`、`tests/`、`examples/`、`docs/`
- **理论到代码映射** — 每个模块在 `docs/` 中包含公式推导和课程对标说明
- **AMO 物理仿真库** — Schrodinger 求解器、SCF 收敛、DFT 泛函、散射截面计算、光谱生成器等

## 构建方式

每个子模块均可独立构建。进入对应目录执行：

```bash
cd mini-atomic-structure
make all    # 构建库和示例程序
make test   # 运行测试
```

需要 **GCC** 和 **GNU Make**。

## 项目结构

```
16. mini-atomic-molecular/
├── mini-atomic-structure/        # 类氢原子与多电子原子，精细/超精细结构
├── mini-bose-einstein/           # 玻色-爱因斯坦凝聚，GPE，Bogoliubov 理论
├── mini-cold-atom/               # 激光冷却、磁光阱、冷碰撞
├── mini-collision-dynamics/      # 经典/量子散射、共振、分子碰撞
├── mini-molecular-structure/     # 分子几何、对称性、Huckel 理论、势能面
├── mini-quantum-chemistry/       # Hartree-Fock、后HF关联方法、DFT
├── mini-spectroscopy/            # 原子分子光谱、拉曼、荧光、Zeeman/Stark
├── mini-ultrafast-dynamics/      # 飞秒/阿秒动力学、泵浦-探测、高次谐波

```

## 许可证

MIT
