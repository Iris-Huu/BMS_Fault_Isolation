# 当前与历史结果

## 当前结果：12月10日老师反馈修订

入口：[最新报告](window_diagnosis/supervisor_revision_20261210/SUPERVISOR_REVIEW.md)。目录`supervisor_revision_20261210/`保存重标阈值、重新判决、形状工程预算、闭式核对、先验/经验50%边界、分域比较、零假设检查和R5输出；R6不做。旧注入分数、窗口、模型与协方差不改。

下面12月8日与12月9日结果均为旧阈值基线，仅追溯，不再作为当前性能。新版主表明确区分Gaussian名义功效设计、约50%GLR转折和半合成注入经验表现。

## 历史计算结果：12月8日新协议

- [R1/R2报告](window_diagnosis/required_revision_20261208/R1_R2_REVIEW.md)：不重叠窗口、统一标定、配对评价与逐窗预测。
- [R3/R4报告](window_diagnosis/design_voltage_revision_20261208/R3_R4_REVIEW.md)：先验设计预算、完整KL对照与同窗电压基线。
- [审阅图](window_diagnosis/revision_figures_20261208/README.md)、[数值冻结清单](window_diagnosis/numerical_freeze_20261209/manifest.json)。审阅图尚非最终投稿排图。
- 128个按窗长计的评价窗口中127个可正式判决；不同窗长、幅值和环境界复用同一电芯记录，不能合并当作独立重复。

以下全部是12月7日及更早的历史导航。“图1—6”“main”和“全量”等命名来自当时协议，不代表12月8日新方案的最终论文图表。旧表可以追溯，不能用于替换新版统计。

## 历史导航（截至12月7日）

最新窗口结果与图1/5/6：`window_diagnosis/full_repair_20261207/`，报告为`FULL_REVIEW.md`。当前图6已匹配MSO1温度协方差与标定环境界，并分别报告名义KL、实际GLR的Gaussian参照、注入经验边界。

`window_diagnosis/main/`是修复前保留的实验记录，下表和其freeze_review用于追溯；当前性能和结论应读取全量目录。小批复核保留在`pilot_repair_20261207/`。


项目首页：[START_HERE.md](../START_HERE.md)。本目录同时保留阶段证据与当前修订实验，不应仅按周次判断版本新旧。

## 正式证据来源

| 目录 | 内容 | 使用方式 |
| --- | --- | --- |
| `week1/structural/` | 结构矩阵、MSO、图 2 | 符号参考模型的定性结论 |
| `week2/` | 参数标定、数据来源、验证与比较 | 建模依据；部分是历史参数设置 |
| `week3/preparation/` | model-v1、Cycle3 协方差、数据接口与冻结记录 | 修订实验的前置输入 |
| `week3/quantitative/` | 热通道比较、预测距离与边界、图 3/4 | 有条件的模型预测 |
| `window_diagnosis/main/` | 原修订注入、配对隔离、在线检测、图 1/5/6 | 修复前历史依据 |
| `window_diagnosis/pilot/` | 早期试跑与起点 | 非正式主性能；主实验依赖其排除起点 |
| `week4/`、`week5/` | 旧诊断版本结果 | 历史证据，不与修订版本混用 |

## 当前主实验文件

下列文件均位于 `window_diagnosis/main/`：

| 文件 | 回答的问题 |
| --- | --- |
| `freeze_review.txt` | 实验范围、已知问题和结论限制是什么？ |
| `freeze_manifest.json` | 哪些源码、输入和产物对应这次冻结？ |
| `settings.json` | 故障幅值、重复数、种子和数据来源是什么？ |
| `coverage.csv` | 每组有多少起点、是否有阈值？ |
| `calibration_windows.csv` | 环境界限和阈值由哪些健康窗获得？ |
| `scores.csv` | 每次窗口检验及其同窗健康对照是什么？ |
| `isolation_performance.csv` | 按工况、长度、故障和幅值汇总的正确数是多少？ |
| `healthy_false_isc.csv` | 健康窗被误判为短路的比例是多少？ |
| `confusion_counts.csv` | 各真实标签与判决的计数是多少？ |
| `predictions.csv` | 同批起点的 KL 预测值是多少？ |
| `predicted_observed_boundary.csv` | 离散预测边界与注入观测边界是否一致？ |
| `online_detection_trials.csv` | 每次在线检测是否报警、健康对照是否报警、延迟是多少？ |
| `online_false_alarms.csv` | 独立健康曝光上的每小时报警次数是多少？ |
| `online_baseline_comparison.csv` | 在线检测与三种基线的汇总比较 |
| `online_settings.json` | 在线预热、阈值和标定来源是什么？ |
| `online_healthy_exposure.csv` | 健康报警率的曝光分母如何构成？ |
| `online_unsupported_starts.csv` | 哪些起点因不足因果预热而未纳入？ |

在线汇总表中的 `median_delay_s` 针对全部检出；如果报告“故障报警且健康对照不报警”的延迟，需从逐次记录筛选 `detected_without_control_alarm` 后计算。

## 论文图表对应

| 图表 | 当前文件或数据 |
| --- | --- |
| 图 1：模型与故障位置 | `window_diagnosis/main/figure1_model_and_faults.pdf` |
| 图 2：结构可隔离性 | `week1/structural/figure2_structural_isolability.png` |
| 图 3：窗口长度与可区分度 | `week3/quantitative/figure3_distinguishability.pdf` |
| 图 4：预测电阻边界 | `week3/quantitative/figure4_resistance_boundary.pdf` |
| 图 5：故障与同窗健康残差 | `window_diagnosis/main/figure5_residuals.pdf` |
| 图 6：预测与注入边界 | `window_diagnosis/main/figure6_prediction_vs_injection.pdf` |
| 表 1：修订性能数据来源 | `window_diagnosis/main/online_baseline_comparison.csv`、`online_false_alarms.csv`、`isolation_performance.csv` |

`week5/table1_performance.csv` 是旧版表格，不代表当前修订性能。预测图 3/4 与修订注入图 6 的窗口抽样、环境处理和判据存在区别，不能把它们视为已自动一致。

## 当前代码与历史检查点

本次整理没有重写此处既有实验结果及清单。结果可以在后续方法修改后重新生成，现有 freeze 清单只是历史检查点。原冻结源码位于 `../archive/frozen_20261206_code/`；当前代码版本和哈希另存于项目根目录 `CODE_VERSION.json`。只读工具会分别核对两者，避免把新组织结构误标为生成原实验结果时的源码。

## 最新可选补充

`window_diagnosis/supplement_mso2_online_20261207/`：真正MSO2的敏感性、支持域标记，以及新跑的温度CUSUM误报与检出记录。`SUPPLEMENT_REVIEW.md` 明确区分正确数值构造、真实背景适用域限制与在线检测性能；不替代全量MSO1窗口结果。
