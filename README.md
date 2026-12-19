# BMS 电流传感器偏置与内短路可区分性研究

**在没有健康参照电芯的情况下，只凭电压、电流和温度，能把多弱的电池内短路与电流传感器偏置区分开？**

本项目围绕这个问题，建立单体锂离子电池的电热模型，分析故障在什么条件下具有不同的结构特征，再计算有限观测窗口和环境温度不确定性对区分能力的限制，形成热通道设计准则，并在公开健康实测数据上进行模型差分故障注入验证。

仓库包含研究所用的模型、结构分析、参数与噪声标定、窗口检验、结果表格、图形及校验工具。读者可以直接查看已有结果，也可以检查计算实现，或在取得原始数据后重新运行实验。

> **结果的性质：** 实验使用 Panasonic 18650PF 的健康实测背景，加上模型计算的故障增量。这里的“验证”是给定模型、数据和不确定性条件下的验证；仓库尚未包含真实内短路硬件试验或完整在线诊断系统。

## 快速导航

- **核对当前论文：** [论文图表、结果文件与代码对应清单](paper/PAPER_REVIEW.md)（含图2、图3绘图数据与来源记录）。

- **先了解研究：** [问题背景](#1-研究什么问题) · [方法](#2-研究方法) · [主要结果](#3-目前得到什么结果)
- **查看证据：** [完整结果报告](results/window_diagnosis/supervisor_revision_20261210/SUPERVISOR_REVIEW.md) · [结构条件](results/window_diagnosis/supervisor_revision_20261210/r5/R5_REVIEW.md) · [结果文件索引](results/README.md)
- **使用代码：** [安装与检查](#5-安装与快速检查) · [数据与复现](#6-数据准备与实验复现) · [实验入口索引](experiments/README.md)

## 1. 研究什么问题？

### 为什么电流偏置会与内短路混淆？

电流传感器偏置是电流读数中叠加的误差；内短路则在电芯内部形成额外的漏电通路。两者都可能使“测得的电流”与“电芯真实的电荷变化”不一致，干扰基于电荷平衡或电压变化的故障判断。

如果电池组中存在可用的健康参照电芯，可以利用单体之间的差异增加判别信息。本项目关注缺少这种参照的单体监测场景，例如单电芯设备或没有独立参照单体的监测对象。

### 为什么加入温度？

内短路除改变电芯电流外，还产生短路自身的焦耳热；传感器读数偏置本身不会产生这部分热量。因此，温度可能提供电压、电流之外的区分信息。

但环境变暖同样会使电芯升温。短窗口、较大的环境温度偏差、相关噪声和模型误差，都可能掩盖弱短路的热响应。**有温度测量，并不意味着一定能识别任意微弱的短路。**

项目具体回答三个问题：

1. **结构条件：** 温度测量、热平衡方程及环境温度信息分别起什么作用？
2. **定量边界：** 给定窗口长度、噪声和环境偏差界，能够区分的最大短路电阻是多少？
3. **设计与验证：** 能否由目标短路电阻反推环境精度要求，并用同一评价协议核对边界与实际判决？

短路电阻越大，漏电与附加产热通常越弱，因此“能区分到更大的电阻”意味着能分析更弱的短路。这里的边界随模型、工况和不确定性条件变化。

## 2. 研究方法

### 2.1 电热模型与参数来源

电学部分采用二阶RC等效电路，描述SOC（荷电状态）、极化动态和端电压；热学部分采用单节点集总热模型，描述电芯产热及其与环境的换热。

- 电流以放电为正，区分外部电流、电芯电流和短路漏电流。
- 内短路以并联电阻表示，热平衡中保留短路自身的附加产热 `i_s V = V²/R_isc`。
- 电流偏置进入传感器测量关系。
- 数值分析使用已冻结的 `model-v1` 参数及Cycle 3健康残差的有色协方差，考虑误差随时间相关的影响。

常参数符号模型用于结构分析；带参数映射的数值模型用于轨迹计算和实验。参数、OCV与噪声来源保存在 [参数标定结果](results/week2/) 和 [冻结输入](results/week3/preparation/) 中。

### 2.2 结构分析：先判断有没有区分所需的信息

使用 `faultdiagnosistoolbox` 分析方程与故障之间的关系，计算结构冗余、最小超定子系统（MSO）及故障签名。

| 模型条件 | 方程数 / 未知量数 | MSO数 | 电流偏置与内短路是否结构可隔离 |
| --- | ---: | ---: | --- |
| 不含热通道 | 11 / 10 | 1 | 否 |
| 只增加温度测量，不加入热平衡 | 12 / 11 | 1 | 否 |
| 热平衡与温度测量，环境温度已知 | 14 / 12 | 6 | 是 |
| 环境温度为任意未知信号 | 14 / 13 | 1 | 否 |
| 环境温度为未知常数，显式加入常值约束 | 16 / 14 | 6 | 是 |

以上目标故障对在混合与积分因果分析下结论一致，详细方程及矩阵见 [结构变体报告](results/window_diagnosis/supervisor_revision_20261210/r5/R5_REVIEW.md)。

结构可隔离说明存在不同的故障约束，不保证在实际噪声、有限时长和弱故障条件下也能可靠区分。

### 2.3 定量边界与热通道设计准则

在实测工况上计算故障及环境偏移的响应，利用健康残差协方差对响应进行加权，比较仅电压与加入温度后的可区分度。

环境温度偏差限制在 ±Δa 内。对短路产热与环境响应近共线的情况，热通道边界可以近似写成：

$$
R^* = \frac{\kappa}{\Delta_a-b_0+\delta},
\qquad
\kappa = \frac{\operatorname{mean}(V^2)}{hA}.
$$

其中，`b₀` 表示背景环境偏移，`hA` 为换热系数，`δ` 表示热响应形状的分辨要求。这个关系把目标电阻、环境不确定度、噪声和观测时长联系起来。

同一形式在项目中有两种用途：

| 用途 | 分辨要求 | 解释 |
| --- | --- | --- |
| 工程设计预算 | δ_shape = √(2D*) / ‖s_a‖，D* ≈ 11.2053 | 虚警设计值1/3600、目标检出功效90%；可由先验参数与协方差计算 |
| 窗口GLR边界 | δ_GLR = √c / ‖s_a‖ | c为健康标定的GLR阈值，用于分析约50%识别转折 |

`s_a` 是经协方差白化后的环境热响应。平均温度分辨率 `δ_w` 仅保留为长窗口近似，当前工程表使用形状分辨率 `delta_shape_prior_c`。这两种设计目标不能混用。

### 2.4 窗口检验与条件验证

主方法在MSO1温度残差上构造广义似然比检验（GLR），比较“有界环境偏移”与“有界环境偏移加短路附加产热”两种解释。仅电压GLR作为同窗基线。

评价使用10、30、60分钟窗口，并遵循以下协议：

- 同一记录、同一窗长内采用不重叠起点；每个故障窗口配有同窗健康对照。
- 短路电阻测试档位为10、30、50、70、100、150、200、300、1000 Ω。
- 环境偏差界取0.2、0.35、0.5 ℃，同时报告原背景和温度压力场景，并分别统计静置与驾驶。
- 温度、电压阈值分别用健康数据标定。Gaussian零假设以环境正端点 `+Δa` 为中心，并加入有限模拟分位保护。
- 同窗健康背景下的闭式一致性只作数学与实现核对；条件验证另比较预先指定的中心/最坏背景边界与经验50%识别边界。

MSO1不使用电流读数，对读数偏置不敏感。它单独无法区分健康与偏置，因此项目不将“偏置与健康得到相同分数”计为偏置分类成功。

## 3. 目前得到什么结果？

### 3.1 温度提供额外信息，但环境偏移会明显削弱识别能力

下表均为 **100 Ω短路、Δa=0.35 ℃**，采用当前健康标定阈值。

“配对识别 `k/n`”要求故障窗判为短路，且对应健康窗没有被误判。分母是该窗长下具备有效判决条件的窗口数。

| 窗口长度 | 温度GLR：原背景 | 温度GLR：压力场景 | 仅电压GLR |
| --- | ---: | ---: | ---: |
| 10 min | 43/99 | 5/99 | 1/99 |
| 30 min | **19/22** | **10/22** | **1/22** |
| 60 min | 6/6 | 3/6 | 0/6 |

30 min、100 Ω是主要展示例：温度在原背景下提供了额外判别信息，压力场景下识别数则明显下降。相关30 min健康对照均未观测到误判；零次观测误判不等于真实误报概率为零。一小时只有6个有效评价窗，不能据此推断稳定的长期性能。

压力场景在原温度背景上叠加负向环境热响应，电压输入保持原样；它没有覆盖真实环境变化对电池全部电学参数的影响。

仅电压方法在更强短路下仍有作用，例如30 min、10 Ω时配对识别为 **15/22**。部分10 min电压阈值约154—220，主要受健康数据上的电压模型误差抬高；其拟合等效电流偏置不能当作真实传感器故障。详情见 [完整报告](results/window_diagnosis/supervisor_revision_20261210/SUPERVISOR_REVIEW.md)。

### 3.2 工程预算与判决结果需要分别理解

形状准则给出的90%功效工程预算显示：

- **10 min、100 Ω：** 99个窗口均无法在该设计目标下满足要求，即使环境偏差为零。
- **60 min、150 Ω：** 7个先验设计窗口中6个可行；可行窗口允许环境偏差半宽的中位数约 **0.1136 ℃**。

这些是先验设计要求，不能直接当作实际检出率，也不能直接等同于温度传感器的数据手册精度。环境预算还包含环境代理与模型偏移。一小时先验设计有7窗，正式GLR评价仅6窗，二者分母不同。

完整档位、置信区间、静置/驾驶分组及先验边界对照均保存在CSV中：

| 要查看的内容 | 文件 |
| --- | --- |
| 方法表现、原背景与压力场景 | [performance.csv](results/window_diagnosis/supervisor_revision_20261210/performance.csv) |
| 健康误判 | [healthy_false_isc.csv](results/window_diagnosis/supervisor_revision_20261210/healthy_false_isc.csv) |
| 温度与电压阈值 | [calibration_summary.csv](results/window_diagnosis/supervisor_revision_20261210/calibration_summary.csv) |
| 形状工程预算 | [engineering_precision_summary.csv](results/window_diagnosis/supervisor_revision_20261210/engineering_precision_summary.csv) |
| 先验边界与经验50%识别边界 | [prior_vs_empirical_r50.csv](results/window_diagnosis/supervisor_revision_20261210/prior_vs_empirical_r50.csv) |
| 同窗闭式核对 | [closed_form_consistency.csv](results/window_diagnosis/supervisor_revision_20261210/closed_form_consistency.csv) |

## 4. 仓库结构与阅读顺序

| 目录 | 内容 |
| --- | --- |
| [src/](src/) | 电热模型、数据接口、结构分析、GLR、可区分度和设计准则 |
| [experiments/](experiments/) | 参数标定、冻结输入准备、注入实验及健康重标定入口 |
| [tests/](tests/) | 物理关系、GLR数值实现、工程预算与结构条件检查 |
| [tools/](tools/) | 结果汇总、审计和当前仓库文件校验 |
| [results/week1/structural/](results/week1/structural/) | 基础参考模型的结构分析 |
| [results/week2/](results/week2/) | 参数、OCV、噪声及标定来源证据 |
| [results/week3/](results/week3/) | 冻结model-v1、Cycle 3协方差与名义定量分析 |
| [results/window_diagnosis/](results/window_diagnosis/) | 原评分输入和当前修订结果 |
| [paper/](paper/) | 写作计划、贡献核对及结论工作稿 |

**只想理解项目：** 先读本README，再读 [当前结果报告](results/window_diagnosis/supervisor_revision_20261210/SUPERVISOR_REVIEW.md) 和 [结构条件](results/window_diagnosis/supervisor_revision_20261210/r5/R5_REVIEW.md)。

**想检查方法：** 从 `src/model.py`、`src/structural_variants.py`、`src/diagnoser.py`、`src/design_baseline.py` 入手；随后查看健康重标定脚本和结果汇总脚本。

**想重新运行：** 按下面的安装与复现说明操作，完整入口见 [experiments/README.md](experiments/README.md)。

## 5. 安装与快速检查

### 5.1 获取代码与安装环境

研究环境使用Python 3.12，依赖版本记录在 [requirements.txt](requirements.txt)。

Windows PowerShell：

```powershell
git clone https://github.com/Iris-Huu/BMS_Fault_Isolation.git
cd BMS_Fault_Isolation
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
```

macOS/Linux可用 `python3.12 -m venv .venv` 创建环境，随后将下文的 `.\.venv\Scripts\python.exe` 换为 `.venv/bin/python`。路径写法可以跨平台替换，完整实验是否可复现仍取决于数据和依赖是否齐备。

### 5.2 不重跑实验，检查已有代码与结果

```powershell
.\.venv\Scripts\python.exe -B tools/verify_repository.py
.\.venv\Scripts\python.exe -B -m unittest tests.check_supervisor_revision tests.check_required_revision tests.check_design_baseline tests.check_window_repair
```

第一条使用Python标准库核对当前文件清单，不需要原始MAT数据。第二条运行18项核心检查，覆盖GLR、形状工程预算、原评分不变性及结构变体，也不需要重新注入故障。

当前18项核心检查已在本地Windows虚拟环境通过；原bms环境还保留了另目录重标定复现回执。这些记录不等同于对任意全新系统完成安装及全量实验验证。

## 6. 数据准备与实验复现

### 6.1 原始数据

主要数据来自 [Panasonic 18650PF Li-ion Battery Data，Mendeley Data V1](https://data.mendeley.com/datasets/wykht8y7tg/1)（DOI：10.17632/wykht8y7tg.1），包括不同温度下的健康驾驶和静置记录。原始MAT与逐行处理数据不随Git仓库发布。

将数据放入 `data/raw/Panasonic_18650PF/`。**以保存的来源清单为准恢复路径，保留文件名、大小写及嵌套目录。** 当前协议包含0、10、25 ℃下的Cycle 4、LA92、US06、UDDS，以及 `10degC Trise with pause` 静置记录；不同压缩包的目录结构不完全相同，不能统一压平。

- [原始数据与处理接口](results/week3/preparation/input_interface.json)
- [当前窗口协议的源文件路径与哈希](results/window_diagnosis/required_revision_20261208/settings.json)

冻结模型、OCV、协方差及已有评分随仓库提供。读取报告与CSV不需要下载原始数据；重建健康标定模板或重新注入时需要对应MAT文件。

### 6.2 复现当前修订：重标阈值，不重跑故障注入

在项目根目录执行，使用新的输出目录：

```powershell
.\.venv\Scripts\python.exe -B experiments/recalibrate_saved_revision.py --output results/window_diagnosis/reproduction
.\.venv\Scripts\python.exe -B experiments/run_structural_variants.py --output results/window_diagnosis/reproduction/r5
.\.venv\Scripts\python.exe -B tools/finalize_supervisor_revision.py --output results/window_diagnosis/reproduction
```

三个步骤依次完成：

1. 从原始健康记录重建标定模板，以环境 `+Δa` 端点零假设重新标阈值，对已存分数重新判决。
2. 计算不同温度测量与环境条件下的结构变体。
3. 汇总方法表现、工程预算、先验/经验边界、图形与审计结果。

此流程使用保留的12月8日温度/电压评分与灵敏度输入。请保留这两个目录：

- `results/window_diagnosis/required_revision_20261208/`
- `results/window_diagnosis/design_voltage_revision_20261208/`

它们是计算依赖及追溯证据，其中的旧阈值与旧报告不能作为当前性能。需要完整重建注入与电压基线时，按 [实验入口说明](experiments/README.md) 另指定输出目录；不要覆盖现有参考结果。

## 7. 如何理解结果的适用范围？

本研究定位为 **指定模型和不确定性下的可区分条件、热通道设计准则与条件验证**。解释结果时需要同时保留以下条件：

- 故障起点已知、参考初始SOC与状态可用，且仅考虑内短路与电流偏置两种单故障解释。
- 预测与注入共享基础模型，部分一致性由构造带来；独立参数失配实验未执行。
- 数据来自同一电芯的健康记录，不同窗长、幅值和场景复用记录；窗口不等于独立电芯重复。
- 一小时健康标定与评价样本较少，0 ℃一小时组仍缺阈值；缺失项不补造。
- Gaussian条件下的名义1%标定目标不能直接视为实际运行中的误报率保证。
- 目前未验证真实短路、跨电芯泛化、未知起点下的完整在线检测与隔离链。

模型与统计量的细节、样本数及局限见 [完整修订报告](results/window_diagnosis/supervisor_revision_20261210/SUPERVISOR_REVIEW.md)。二项置信区间用于呈现有限样本不确定性，不消除单电芯数据的相关性。

## 8. 版本与结果追溯

当前数值依据是 `results/window_diagnosis/supervisor_revision_20261210/`。其原始完整快照已通过标签 [bms-supervisor-20261210](https://github.com/Iris-Huu/BMS_Fault_Isolation/tree/bms-supervisor-20261210) 保存，对应提交 `5aa21ff1fd1b754a70037c41ee57bcd85805aa22`。

主分支在保留数值模型和必要输入的基础上整理了目录及说明；旧源码快照和过时结果仍可从原标签查回。当前版本使用 [repository_manifest.json](results/repository_manifest.json) 校验。原目录中的 `freeze_manifest.json` 记录原标签状态，不能用来要求后续更新的说明文件仍保持旧字节。

## 9. 数据与相关工作

本项目以已有电热建模、结构诊断与温度辅助短路检测研究为基础，关注有界环境和有限窗口下的区分边界与设计要求。

- Kollmeyer, *Panasonic 18650PF Li-ion Battery Data*, Mendeley Data, 2018. [数据集](https://doi.org/10.17632/wykht8y7tg.1)
- Cheng, D’Arpino, Rizzoni, *Optimal Sensor Placement for Multifault Detection and Isolation in Lithium-Ion Battery Pack*, IEEE TTE, 2022. [DOI](https://doi.org/10.1109/TTE.2021.3137462)
- Jia, Brancato, Giglio, Cadini, *Temperature enhanced early detection of internal short circuits in lithium-ion batteries using an extended Kalman filter*, Journal of Power Sources, 2024. [DOI](https://doi.org/10.1016/j.jpowsour.2023.233874)

相关文献与本文区别的核对记录见 [贡献与相关工作审查](paper/contribution_review_20261208.md)。引用代码或使用结果时，请记录所用提交、参数与数据版本，并区分原始实测数据和模型生成的故障增量。
