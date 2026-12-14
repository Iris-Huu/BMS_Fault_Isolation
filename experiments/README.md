# 实验入口

先阅读根目录 [README](../README.md)。当前结果为 `supervisor_revision_20261210`，旧协议仅用于计算依赖与追溯。

| 步骤 | 入口 | 条件 |
| --- | --- | --- |
| 健康标定与参数改进 | `run_week2.py`、`refine_week2.py` | 原始数据；已冻结模型不必重跑 |
| 冻结模型输入准备 | `prepare_week3.py` | 保留model-v1与Cycle3协方差 |
| 原定量计算 | `run_week3.py`、`verify_week3.py` | 冻结模型与原始数据 |
| R1/R2不重叠窗口注入 | `run_required_revision.py` | 生成12月8日协议输入，包含注入 |
| R3/R4先验与电压基线 | `run_design_voltage_revision.py` | 使用R1输入，包含电压注入 |
| 当前健康重标阈值 | `recalibrate_saved_revision.py` | 复用已存分数，不重跑注入 |
| R5结构变体 | `run_structural_variants.py` | 仅结构计算 |
| 当前汇总与审计 | `../tools/finalize_supervisor_revision.py` | 前述重标定输出 |

从既有评分复现当前结果的命令见根目录README。完整重建R1及R3输入时，必须另指定输出目录：

```powershell
.\.venv\Scripts\python.exe -B experiments/run_required_revision.py --output results/window_diagnosis/r1_reproduction
.\.venv\Scripts\python.exe -B tools/review_required_revision.py --output results/window_diagnosis/r1_reproduction
.\.venv\Scripts\python.exe -B experiments/run_design_voltage_revision.py --input results/window_diagnosis/r1_reproduction --output results/window_diagnosis/r3_reproduction
.\.venv\Scripts\python.exe -B tools/review_design_voltage_revision.py --output results/window_diagnosis/r3_reproduction
```

重标阈值脚本中的OLD_T/OLD_V指向保留的原输入，用于冻结数值复现；上述另目录实验不会自动替换它们。

`run_main_window_diagnosis.py`保留是因为R1复用其窗口支持函数，同时可追溯旧协议。旧在线、MSO2与窗口汇总入口保留供专门补充实验使用，不作为当前主结果；其旧结果可从原冻结标签查回。四个仅转发旧命令的week4/5兼容入口已移除。
