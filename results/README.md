# 结果索引

当前数值只读 [修订报告](window_diagnosis/supervisor_revision_20261210/SUPERVISOR_REVIEW.md)及其同目录CSV。

| 文件 | 用途 |
| --- | --- |
| `performance.csv` | 按窗长、环境界、原背景/压力及静置/驾驶报告配对k/n与区间 |
| `healthy_false_isc.csv` | 健康误判；每个物理健康窗只计一次 |
| `calibration_summary.csv`、`calibration_windows.csv` | 温度/电压的端点零假设阈值 |
| `engineering_precision_summary.csv` | 形状δ的90%功效工程预算 |
| `prior_vs_empirical_r50.csv` | 先验中心/最坏边界与经验50%识别边界 |
| `closed_form_consistency.csv` | 同窗闭式核对，不是独立预测验证 |
| `r5/` | 结构变体的方程、矩阵和结果 |
| `test_receipt.json`、`reproduction_receipt.json` | 原环境的18项检查及另目录健康重标定复现回执 |
| `repository_manifest.json` | 整理后当前文件的字节清单 |

`week2/`与`week3/preparation/`保存冻结模型的参数来源、OCV、噪声及健康数据接口；`week3/quantitative/`为独立的名义KL计算，不能冒充当前GLR性能。

`required_revision_20261208/`、`design_voltage_revision_20261208/`是当前重标定的原评分及灵敏度输入，必须保留。旧报告只用于追溯。`pilot/window_support.csv`是旧窗口入口读取的排除清单，不是当前性能。

原标签 `bms-supervisor-20261210`完整保留历史。主分支移除了重复快照、早期week4/5结果、旧main/pilot实验输出、旧图与过时回执。原冻结清单只描述原标签；当前仓库请运行 `python -B tools/verify_repository.py`。原始数据和虚拟环境不在清单内。
