# 非绝热载流子动力学理论计算方法

> 一份从 Tully 最小面跳跃（FSSH）推导到 PYXAID / CP2K 实操参数的中文教程，覆盖 KS 轨道近似、经典路径近似（CPA）、DISH 退相干修正与 VASP 相位修正；并附一套**支持变胞（晶胞随轨迹变化）的 CP2K 高斯基 NAC 实现**。

本仓库是一份**学习型笔记 / 教程**，目标是把"面跳跃 + 非绝热分子动力学"这条链路从第一性原理一路推到能真正跑起来的 PYXAID 计算：公式尽量给全、每一步推导的动机都写清楚、数值实现中容易踩的坑（尤其是相位随机性问题）单独成章。

> **为什么变胞 NAC 要用 CP2K？**
> 晶胞随轨迹变化时，平面波基组（VASP、Quantum ESPRESSO 等）的基函数数目会随晶胞改变——同一个截断能下能容纳的平面波数不同，相邻两帧波函数的维数就对不上，**内积无定义，NAC 算不出来**。
> 高斯基与数值原子轨道（CP2K、OpenMX、ABACUS、FHI-aims）的基函数挂在原子上，数目只由原子与基组决定、与晶胞无关，所以两帧之间可以正常做重叠积分。
> 代价是要处理 S 矩阵、cross-time 重叠与相位三个问题，详见 **[cp2k/variable-cell-nac.md](cp2k/variable-cell-nac.md)**。

> **无法访问 GitHub？**
> 本文档在 **[allergicrosen.xyz/p/fssh](https://allergicrosen.xyz/p/fssh/)** 提供镜像站，内容与本仓库同步，国内网络可直接打开，无需任何代理。
> 镜像站适合在线阅读；需要克隆代码或提 Issue 时仍请使用 GitHub。

**[查看 NAC 对照图](cp2k/README.md)**，包括 CP2K 与 VASP 的带边和陷阱态耦合，以及变胞时三种晶格选择对跨帧重叠矩阵计算结果的影响。

## 内容概览

正文见 **[FSSH.md](FSSH.md)**（GitHub 上可直接渲染，含公式与插图）。

| 章节 | 内容 | 建议 |
| --- | --- | --- |
| 一、最小面跳跃（FSSH）主要推导 | 哈密顿量 → 含时薛定谔方程与波函数展开 → 投影 → 密度矩阵 → 跃迁概率与速度调整，公式 (1)–(57) | 核心理论，建议完整精读 |
| 二、含时密度泛函理论下的面跳跃 | KS 轨道近似（Slater 行列式简化）、经典路径近似 CPA、量子退相干修正 DISH（随机演化算符、退相干时间、随机判断） | 做 PYXAID 计算请读 §2.2、§2.3 |
| 三、结论 | FSSH 的局限性与适用边界 | 快速浏览 |
| 四、PYXAID 设置 | `params[...]` 各关键词含义与取值建议 | 实操时对照查阅 |
| 五、相位修正 | VASP 每个离子步对角化得到的相位随机，直接套公式会引入虚部噪声，给出脚本中的修正算法 | 理解"为什么必须做" |
| 六、全电子校正 | 占位，待补 | — |
| 七、附录：所需量子力学基础 | 波函数、算符、测量、薛定谔方程、全同粒子假设 | 查阅用，不必顺读 |

## 按目的阅读

- **第一次接触 FSSH，想完整走一遍推导**：§1 → §2 → §3。
- **只想跑 PYXAID 出载流子寿命**：§2.2（CPA 与玻尔兹曼修正）→ §2.3（DISH 物理图像，公式略读）→ §4（参数）→ §5（相位修正）。
- **写文章需要引用与公式出处**：直接看文末"参考文献"，并按章节回查原始公式编号。

## 仓库结构

```
.
├── README.md     # 本文件
├── FSSH.md       # 教程正文（主文档）
├── LICENSE       # 文档的 CC BY 4.0 许可全文
├── fig/          # 正文插图（image1.png … image17.png）
├── cp2k/         # CP2K 高斯基 NAC 计算脚本与输入模板
│   ├── cp2k_gaussian_nac_parallel.py
│   ├── cp2k_nac_parallel.sh
│   ├── cp2k_nac.sh            # 自旋极化示例
│   ├── stitch_nac_segments.py
│   ├── stitch_phase_corr.py
│   ├── make_phase_bridge.py
│   ├── make_res.sh
│   ├── namd.py
│   ├── read-en-diff-vasp.pl
│   ├── read-nac-vasp.pl
│   ├── input.inp
│   ├── variable-cell-nac.md  # 变胞 NAC 的原理与实现要点
│   ├── workflow.md   # 从轨迹到 NAC 的端到端流程
│   ├── LICENSE   # 代码的 Apache-2.0 许可全文
│   └── NOTICE    # 第三方来源与修改说明（nano-qmflows）
└── .gitignore    # 排除本地 PDF 参考资料、Python 缓存与运行产物
```

> 说明：原始 PDF 文献仅作为本地写作参考，未纳入仓库；如需阅读请自行从期刊获取。

## CP2K 高斯基 NAC 脚本（支持变胞）

`cp2k/` 目录是正文 §2 方法的一个可运行实现：把 NAC 从平面波（VASP / PYXAID）搬到高斯基组（CP2K）。**这是本仓库相对其他 FSSH 教程的主要差异点——它能在晶胞随轨迹变化的体系（相变、变胞 MD、NPT 轨迹）上算 NAC**，而平面波基组的软件在这些体系上做不了。

核心是给 overlap 矩阵夹上 cross-time 的 AO 重叠：

$$\langle \psi_i(t) \mid \psi_j(t+\Delta t) \rangle = C_i^\dagger S_{\text{cross}} C_j$$

为什么必须是"cross-time"而不是单帧的 $S$、为什么平面波基组失效、S 矩阵与 Löwdin 正交化的关系、相位为什么必须修——见 **[cp2k/variable-cell-nac.md](cp2k/variable-cell-nac.md)**。

| 文件 | 作用 |
| --- | --- |
| `cp2k_gaussian_nac_parallel.py` | 高斯基 time-overlap NAC 主程序，含合并体系构造、全窗口重排或仅校正 MO 相位、活性窗检查 |
| `cp2k_nac_parallel.sh` | Slurm 驱动脚本，逐帧计算并缓存相邻帧的重叠矩阵 |
| `cp2k_nac.sh` | 另一套自旋极化参数示例，调用同一 Python 主程序 |
| `stitch_nac_segments.py`、`make_phase_bridge.py`、`stitch_phase_corr.py` | 为相邻段的共用帧建立轨道映射，从缓存连续重建哈密顿量 |
| `make_res.sh`、`namd.py` | 从 0 开始建立文件链接，提供两态 PYXAID 输入示例 |
| `read-en-diff-vasp.pl`、`read-nac-vasp.pl` | 从 res 中提取能级差和耦合，使用从 0 开始的态下标 |
| `input.inp` | CP2K 模板输入（`RUN_TYPE ENERGY_FORCE`，通过 `&PRINT / &AO_MATRICES` 输出 AO 重叠矩阵供脚本解析） |
| `variable-cell-nac.md` | 变胞 NAC 的原理说明：局域基组 vs 平面波基组、S 矩阵与 Löwdin 正交化（含推导附录）、cross-time 重叠、相位修正 |
| `workflow.md` | 从轨迹到 NAC 的端到端流程：增强采样（metaD）→ 路径采样（TPS）→ 机器学习势训练数据配平 → CP2K 逐帧计算 |

**不知道怎么拿到轨迹？** 先看 [cp2k/workflow.md](cp2k/workflow.md)：它解释了为什么普通 MD 到不了稀有事件、metaD 与 TPS 各解决什么问题、机器学习势的训练数据为什么会在鞍点区域失效，以及变胞体系里 TPS 打靶必须注意的时间反演细节。

**依赖**：Python 3 + NumPy；CP2K 需开启 `&AO_MATRICES` 打印重叠矩阵。

> 主程序中 NAC→Hvib 的处理链改编自 [nano-qmflows](https://github.com/SCM-NV/nano-qmflows)（Apache-2.0）。涉及哪些函数、作了哪些修改，见 [`cp2k/NOTICE`](cp2k/NOTICE)。

**自检**（验证基组、赝势、MO 重叠与相位对齐是否正确）：

```bash
python cp2k_gaussian_nac_parallel.py selftest --xyz frame.extxyz --frame 0 \
    --basis gth-dzvp-molopt-sr --pseudo gth-pbe --xc pbe
```

**批量计算**：

```bash
python cp2k_gaussian_nac_parallel.py nac --xyz frame.extxyz --frame-t 0 --frame-tdt 1 \
    --dt 1.0 --bmin 160 --bmax 200 --basis gth-dzvp-molopt-sr --pseudo gth-pbe --xc pbe

sbatch cp2k_nac_parallel.sh
```

运行前请在 `cp2k/` 下修改 `input.inp` 中的三个数据文件路径、元素和基组，并在驱动脚本顶部配置 Slurm 分区、`CP2K_ENV`、帧路径、采样步长和轨道窗口。已通过模块加载 CP2K 时可保留空的 `CP2K_ENV`。缓存后处理需要 Python 3、NumPy 和 SciPy。

### 两种态跟踪与分段拼接

默认的 `NAC_SETS` 同时输出两套结果。两者在近简并区可能跟踪到不同的电子态。

| 输出目录 | 轨道处理 |
| --- | --- |
| `run_nac/phase_corr/ham_ry` | `perm` 在整个活性窗内做最大重叠指派、近简并簇旋转和相位校正 |
| `run_nac/phase_corr_noreorder/ham_ry` | `phase` 保留逐帧能量顺序，仅校正符号 |

**版本兼容性**　当前 `wfn-nac` 和拼接脚本按 PYXAID 的约定写出 Ry 单位的 `ham_ry`，虚部为 `−ℏd`。请用新目录重新生成整段输出，避免混用旧文件。重排模式允许跨越占据边界。如需复现 V/C 分块匹配及块间指标，请使用[旧版脚本与配套驱动](https://github.com/wkpahuwkp98/cp2k-nac-fssh/tree/36d67dafc03935cdce077a25f0a0e0c881b65f9b/cp2k)。

单段可直接使用已保存的原始缓存。以下示例假设段目录与脚本位于同一工作目录。

```bash
python stitch_phase_corr.py --segment seg01/pair_cache/average --track phase --outdir single_phase
```

多段输入须按时间顺序排列，相邻段共用一帧，保留该帧在两段中的 WFN 和重叠矩阵。各段应使用相同的能带窗口、全局编号、步长和晶胞约定。`frac` 与 `average` 的缓存分开处理。

```bash
python stitch_nac_segments.py seg01 seg02 --choices average --outdir phase_corr_global
```

输出为 `phase_corr_global/average/ham_ry` 和 `phase_corr_global/average_noreorder/ham_ry`。自旋极化时分别指定 `--spin 1`、`--spin 2` 并使用不同输出目录。检查拼接日志中的边界警告和共用帧本征值差异。脚本可能在发出警告后继续写文件，遇到异常时先核实相邻帧的来源。

在单独的寿命计算目录中运行 `sh /path/to/make_res.sh /path/to/ham_ry`。每套结果使用独立目录。按实际文件对数设置 `namd.py` 的 `Ham_size` 并相应调整初始时刻。示例的 4001 帧对应 4000 对，活性窗为零基 122–142，PYXAID 中的一基 `[10, 11]` 对应窗口内零基 `[9, 10]`。请核对占据边界、态跟踪方式及时间步长，再在装有 PYXAID 的环境中运行示例。

## 阅读方式

- **在线（国内推荐）**：镜像站 [allergicrosen.xyz/p/fssh](https://allergicrosen.xyz/p/fssh/)，无需代理即可访问，网页排版针对阅读做过优化。
- **在线（GitHub）**：直接点开 [FSSH.md](FSSH.md)。GitHub 支持 LaTeX 公式渲染，但复杂公式偶有排版偏差。
- **本地（推荐，公式排版最稳）**：用支持 MathJax/KaTeX 的编辑器打开，例如 VS Code + Markdown Preview Enhanced、Typora、Obsidian。

```bash
git clone https://github.com/wkpahuwkp98/cp2k-nac-fssh.git
```

## 贡献

欢迎提 Issue 指正推导错误、补充 PYXAID 实际参数经验，或补全"六、全电子校正"一节。提交 PR 前请保持公式编号与正文引用一致。

## 相关仓库

- **[gw-bse-wannier-lrtddft](https://github.com/wkpahuwkp98/gw-bse-wannier-lrtddft)** —— 激子与激发态的多体理论中文讲义：从二次量子化到 GW-BSE 与 TDDFT，含 Wannier 方程、GW 近似、Bethe–Salpeter 方程与 OT-SRSH。本仓库讲"激发态怎么随时间演化"，那边讲"激发态本身怎么描述"，可对照阅读。

## 许可

本仓库按内容类型分别授权：

| 范围 | 协议 | 全文 |
| --- | --- | --- |
| 文档：`README.md`、`FSSH.md`、`fig/` | CC BY 4.0 | [LICENSE](LICENSE) |
| 代码：`cp2k/` | Apache-2.0 | [cp2k/LICENSE](cp2k/LICENSE) |

**文档部分** © 2026 wkpahuwkp98，采用 **[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/deed.zh-hans)**（署名 4.0 国际）。你可以自由地**共享**（以任何媒介或格式复制、发行）与**演绎**（修改、转换、再创作），包括商业用途，但须遵守：

- **署名**：注明作者 `wkpahuwkp98`、给出本仓库链接，并标明是否作了修改
- **不得增加限制**：不得对他人施加法律条款或技术措施，限制他人行使许可协议允许的权利

建议引用格式：

> wkpahuwkp98. 非绝热载流子动力学理论计算方法[EB/OL]. GitHub, 2026. https://github.com/wkpahuwkp98/cp2k-nac-fssh

**代码部分**采用 Apache-2.0，原因是 `cp2k/cp2k_gaussian_nac_parallel.py` 中 NAC→Hvib 的处理链改编自 [nano-qmflows](https://github.com/SCM-NV/nano-qmflows)（Copyright 2022 Netherlands eScience Center, Vrije Universiteit Amsterdam，Apache-2.0）。上游要求保留版权声明、附许可全文并声明修改，这些义务分别由 `cp2k/LICENSE`、`cp2k/NOTICE` 与文件头的许可声明承担。
