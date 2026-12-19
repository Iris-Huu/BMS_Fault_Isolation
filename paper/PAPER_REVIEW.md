# 论文审阅与结果对应清单 / Paper review guide

本页对应论文 *Ambient-Temperature Accuracy Requirements for Distinguishing Internal Short Circuits From Current-Sensor Offsets in Single Battery Cells*，整理日期为2026年12月19日。论文PDF另行发送；本页用于核对代码、结果和绘图数据，不代表最终录用版本。

## 给老师的链接

- 仓库：https://github.com/Iris-Huu/BMS_Fault_Isolation
- 本清单：https://github.com/Iris-Huu/BMS_Fault_Isolation/blob/main/paper/PAPER_REVIEW.md
- 当前结果报告：[SUPERVISOR_REVIEW.md](../results/window_diagnosis/supervisor_revision_20261210/SUPERVISOR_REVIEW.md)
- 结构条件：[R5_REVIEW.md](../results/window_diagnosis/supervisor_revision_20261210/r5/R5_REVIEW.md)

私有仓库需要已获授权的GitHub账号才能打开。链接本身不会授予访问权限。

## 论文内容、结果与代码

以下路径均以仓库根目录为起点。当前论文统计取自 `results/window_diagnosis/supervisor_revision_20261210/`；12月8日目录保留计算输入，不使用旧阈值下的结果替代当前结果。

| 论文内容 | 结果或绘图输入 | 实现入口 |
| --- | --- | --- |
| 图1：二阶RC电路与ISC支路 | 论文中的电路示意；此处不将历史参考图标为最终投稿图 | `src/model.py`、`src/structural_model.py` |
| 表I：结构故障特征与环境条件 | `results/week1/structural/`；`results/window_diagnosis/supervisor_revision_20261210/r5/` | `src/structural_model.py`、`src/structural_variants.py`、`experiments/run_structural_variants.py` |
| 图2：环境不确定度与电阻边界 | [Fig2_design_chart_origin.csv](assets/Fig2_design_chart_origin.csv)、[参数及来源哈希](assets/Fig2_design_chart_sources.json) | `src/design_baseline.py`；冻结参数 `results/week3/preparation/model_v1/25C.json` |
| 表II：热通道工程预算 | `results/window_diagnosis/supervisor_revision_20261210/prior_kl_boundaries.csv`；冻结的各温度model-v1参数 | `src/design_baseline.py`；恒压预算用论文公式及形状分辨率计算，不把跨窗汇总中位数当作恒压表项 |
| 图3：10/30/60分钟配对识别率 | [10分钟](assets/Fig3_10min_counts_and_CI.csv)、[30分钟](assets/Fig3_30min_counts_and_CI.csv)、[60分钟](assets/Fig3_60min_counts_and_CI.csv)；原表 `performance.csv` | `src/diagnoser.py`、`src/design_baseline.py`、`tools/finalize_supervisor_revision.py` |
| 图3：50%预测边界标记 | [边界绘图数据](assets/Fig3_boundary_plot.csv)；原表 `prior_vs_empirical_r50.csv` | `tools/finalize_supervisor_revision.py` |
| 表III：识别结果、健康误判与偏置检查 | 同一当前结果目录的 `performance.csv`、`healthy_false_isc.csv`；其余偏置输出见完整报告 | `experiments/recalibrate_saved_revision.py`、`tools/finalize_supervisor_revision.py` |
| 摘要：30分钟100 ohm的19/22、10/22与电压1/22 | `performance.csv`，筛选环境界0.35、全工况、1800秒、100 ohm | 原背景与压力场景分别报告 |

绘图数据是原输出的字节副本，未重新计算或修改结果。历史文件名中的图号与当前论文不同；对应关系与SHA-256记录在 [provenance.json](assets/provenance.json)。绘图数据不等同于最终Origin导出的图片，最终版式以另发的论文PDF为准。

## 核验与复现

安装和完整实验入口见[仓库首页](../README.md)。依赖记录在 [requirements.txt](../requirements.txt)。只核对仓库与18项核心检查，无需重新注入：

```bash
python -B tools/verify_repository.py
python -B -m unittest tests.check_supervisor_revision tests.check_required_revision tests.check_design_baseline tests.check_window_repair
```

从健康原始数据重建标定、重新判决已有分数时，需要先取得公开Panasonic原始MAT文件，并保持来源清单中的路径；以下使用新目录，不覆盖已有结果：

```bash
python -B experiments/recalibrate_saved_revision.py --output results/window_diagnosis/review_reproduction
python -B experiments/run_structural_variants.py --output results/window_diagnosis/review_reproduction/r5
python -B tools/finalize_supervisor_revision.py --output results/window_diagnosis/review_reproduction
```

这三步不重跑故障注入。原始数据：[Mendeley Data V1](https://doi.org/10.17632/wykht8y7tg.1)。数据路径与哈希见 `results/window_diagnosis/required_revision_20261208/settings.json`。原始MAT和逐行处理数据不随Git发布。

结果来自同一电芯的健康实测背景叠加模型故障增量，预测与注入共享基础模型。保留已知起点、参考初值、长窗口样本少和缺失标定组等条件。原有复现回执为同一环境下的重标定复现，不能当作全新环境全量实验验证。
