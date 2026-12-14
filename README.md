# BMS 电流偏置与内短路可区分性

研究无参照电芯条件下，指定电热模型与环境不确定性中的可区分条件、热通道设计准则及条件验证。数据为 Panasonic 18650PF 健康实测记录叠加模型差分故障响应。

## 当前结果

当前性能和工程表唯一入口是 [12月10日修订报告](results/window_diagnosis/supervisor_revision_20261210/SUPERVISOR_REVIEW.md)。原数值冻结标签为 [bms-supervisor-20261210](https://github.com/Iris-Huu/BMS_Fault_Isolation/tree/bms-supervisor-20261210)，对应提交 `5aa21ff1fd1b754a70037c41ee57bcd85805aa22`，已上传。

- 阈值：健康数据上的 +Δa 端点 Gaussian 零假设；温度、电压分别标定，保留有限模拟分位保护。
- 工程表：形状分辨率 `delta_shape_prior_c`；D*=11.205305 的90%功效设计与 GLR 的约50%识别边界分开。
- Δa=0.35 ℃、30 min、100 Ω：温度原背景 **19/22**，温度压力场景 **10/22**，电压 **1/22**；对应健康对照均0/22误判。10 Ω 电压为15/22。
- 同窗健康背景的一致率只作闭式核对；先验中心/最坏边界另与经验50%识别边界比较。
- R5结构变体已完成；R6按反馈不执行。结果依赖参考初始SOC、已知起点、单电芯及共享模型，不是通用在线诊断器。

## 目录

| 路径 | 用途 |
| --- | --- |
| `src/` | 电热模型、数据接口、GLR、结构分析及共享计算 |
| `experiments/` | 标定、模型准备、注入与本轮健康重标定入口 |
| `tests/` | 物理关系、GLR、设计准则与结构条件检查 |
| `tools/` | 结果汇总、审计、当前文件校验与本地Git同步 |
| `results/week1/structural/` | 原参考模型的结构输出 |
| `results/week2/` | 参数标定、OCV与来源证据 |
| `results/week3/` | 冻结model-v1、Cycle3协方差及定量计算 |
| `results/window_diagnosis/required_revision_20261208/` | 重标温度阈值所需的原评分与协议输入 |
| `results/window_diagnosis/design_voltage_revision_20261208/` | 重标电压阈值及形状工程表所需输入 |
| `results/window_diagnosis/supervisor_revision_20261210/` | 当前修订结果、R5及校验回执 |
| `paper/writing_plan_zh_20261209.md` | 已逐处校正数字与状态的原写作计划 |
| `results/repository_manifest.json` | 整理后保留文件的字节校验清单 |

12月8日目录保留是因为重标定和分数不变性检查依赖它们，其旧阈值和报告不能用作当前性能。旧源码快照、重复入口、旧试验结果及重复导航已从主分支移除，仍可在原冻结标签查回。数值模型与当前结果未重算。

原 `supervisor_revision_20261210/freeze_manifest.json` 记录原标签的完整状态，包含已被整理的说明文件。校验当前主分支用下面的新工具；需要校验原快照时在原标签独立检出，不能改写旧冻结清单。

## 环境与数据

使用Python 3.12，在项目根目录执行：

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
```

[Panasonic原始数据](https://data.mendeley.com/datasets/wykht8y7tg/1)放在 `data/raw/Panasonic_18650PF/`，保持源文件名及嵌套结构；另需原研究使用的 `10degC Trise with pause` 数据。原始MAT、逐行处理数据及本地虚拟环境不上传Git。源文件路径与哈希见 `results/week3/preparation/input_interface.json` 及R1设置。读取现有结果和运行主要单元检查不需要重新下载全部数据。

## 校验当前仓库

```powershell
.\.venv\Scripts\python.exe -B tools/verify_repository.py
.\.venv\Scripts\python.exe -B -m unittest tests.check_supervisor_revision tests.check_required_revision tests.check_design_baseline tests.check_window_repair
```

校验工具使用标准库，对当前文件清单逐项验证字节哈希；18项核心检查验证GLR、形状预算、原分数与R5。历史回执来自原bms环境，不能当作全新环境安装复现的证明。

## 仅重新标阈值与汇总，不重跑注入

须有原始健康记录及保留的12月8日评分/灵敏度输入，输出到新目录：

```powershell
.\.venv\Scripts\python.exe -B experiments/recalibrate_saved_revision.py --output results/window_diagnosis/reproduction
.\.venv\Scripts\python.exe -B experiments/run_structural_variants.py --output results/window_diagnosis/reproduction/r5
.\.venv\Scripts\python.exe -B tools/finalize_supervisor_revision.py --output results/window_diagnosis/reproduction
```

完整从原始数据生成R1/R3输入的命令见 [实验入口](experiments/README.md)。不要为整理仓库重新标定model-v1，也不要覆盖冻结结果。

## 本地Git提交状态同步

若文件内容已经同步，但运行环境不允许修改 `.git`，在项目目录的普通PowerShell终端运行：

```powershell
powershell -ExecutionPolicy Bypass -File tools/sync_local_git.ps1
```

脚本先校验本地文件，再获取远端；只有远端清单与本地完全一致时才同步Git索引与分支位置。使用mixed reset，不覆盖工作文件，不清理原始数据或虚拟环境。
