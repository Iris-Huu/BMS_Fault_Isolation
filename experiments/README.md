# 实验入口导航

最新老师反馈修订采用`recalibrate_saved_revision.py --output 新目录`（仅健康模板与阈值重标）、`run_structural_variants.py --output 新目录/r5`（R5）和`../tools/finalize_supervisor_revision.py --output 新目录`（汇总/审计/图表）。参考结果见`results/window_diagnosis/supervisor_revision_20261210/SUPERVISOR_REVIEW.md`。不重跑注入，旧入口保留作历史复现；R6不执行。

最新全量窗口结果见`results/window_diagnosis/full_repair_20261207/FULL_REVIEW.md`。完整复现命令见根目录START_HERE.md；依次运行主窗口实验、汇总、`tools/close_window_experiments.py`。本次不加`--paper`，不重跑在线检测。各入口默认位置仍沿用原设置，运行时应显式指定`--output`。


项目首页：[START_HERE.md](../START_HERE.md)。本目录的脚本大多会计算和保存结果；只读查看请使用 `python3 -B tools/project.py status`。

## 当前修订诊断实验

| 脚本 | 角色 | 执行影响 |
| --- | --- | --- |
| `run_main_window_diagnosis.py` | 主窗口注入实验；在线检测为补充，`--paper` 会同时重算在线对照 | 默认 main；可用 `--output` 指定目录，允许覆盖派生文件 |
| `summarize_window_diagnosis.py` | 核验配对、汇总隔离结果、生成图 1/5/6 | 写汇总表及图；图 5 还会调用仿真与注入 |
| `run_online_diagnosis_comparison.py` | 因果在线检测与三种基线 | 重新计算、写在线结果 |
| `run_window_diagnosis.py` | 历史 pilot 兼容入口 | 正式版不导入；实际代码在归档目录 |

正式入口依赖第三周的输入与协方差接口、第二周 OCV、冻结 model-v1、原始数据，以及 `pilot/window_support.csv` 中的排除起点。`--paper` 不会自动重建这些前置阶段。

## 结构与定量依据

| 脚本 | 作用 | 主要结果 |
| --- | --- | --- |
| `run_structural.py` | 符号参考模型结构分析 | `results/week1/structural/`，图 2 |
| `run_week3.py` | 静置与持续活动段可区分度预测 | `results/week3/quantitative/`，图 3/4 |
| `verify_week3.py` | 解析核对、完整驾驶窗口和热尺度补充计算 | 同上；会写结果，属于计算入口 |
| `prepare_week3.py` | 冻结参数、时序与环境核查、噪声接口准备 | `results/week3/preparation/` |

## 标定、探索与历史诊断

| 脚本或目录 | 用途 |
| --- | --- |
| `run_week2.py` | 基础标定与验证 |
| `refine_week2.py` | 动态标定改进 |
| `calibrate_ocv_25c.py` | 25°C 独立 C/20 OCV |
| `plot_us06.py` | 原始 US06 测量可视化 |
| `comparisons/` | 熵热、参数映射的比较实验 |
| `run_week45.py` | 历史诊断兼容入口；正式版不导入 |
| `summarize_week45.py` | 历史诊断结果汇总及复算 |
| `week5_environment.py` | 历史环境边界敏感性计算 |
| `../archive/experiments/` | 更早的探索脚本 |

## 正式流程与历史流程的分离

正式三个入口从 `src/protocol.py`、`experiment_data.py`、`window_diagnosis.py`、`online_detection.py`、`evaluation.py` 获取协议和公共方法。正式主入口仅在 `--paper` 时串联正式汇总及在线对照。

`run_week45.py`、`summarize_week45.py`、`week5_environment.py` 和 `run_window_diagnosis.py` 的实现位于 `archive/legacy_diagnosis/`。原路径是短兼容入口，直接执行会显示历史入口提示。旧方法的 `thermal_cusum` 使用电压残差，仅为历史复现保留；当前方法在 `src/online_detection.py` 中直接使用温度残差。

正式三个入口默认使用 main，可通过 `--output` 改位置。主实验创建或复用目录，汇总和在线对照读取该目录并写入派生产物；已有结果允许重新生成。结构、参数准备和第三周补充入口仍有原来的写入行为，查看现有结果请使用只读工具。

## 可选MSO2与在线补充

`run_true_mso2_supplement.py --input 主结果目录 --output 补充目录/mso2` 输出真正MSO2及MSO5的明确命名配对残差。`run_online_diagnosis_comparison.py --input 主结果目录 --output 已存在的补充目录/online` 另存温度CUSUM和基线结果。报告由 `tools/summarize_mso2_online.py` 汇总。参考结果在 `results/window_diagnosis/supplement_mso2_online_20261207/`；包含MSO2越域等限制，不改变窗口主结果。
