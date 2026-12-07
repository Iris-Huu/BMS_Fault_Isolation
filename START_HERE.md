# 项目工作入口

当前方法为老师最新反馈对应的 **MSO1温度残差窗口检验**。修复后的全量实验与收尾分析已完成；最新结果见 [FULL_REVIEW.md](results/window_diagnosis/full_repair_20261207/FULL_REVIEW.md)。缺少阈值或窗口的格子已标注，不代表全部工况均验证成功。

| 内容 | 位置 |
| --- | --- |
| 最新全量结果、正确率、边界及图1/5/6 | `results/window_diagnosis/full_repair_20261207/` |
| 小批复核结果 | `results/window_diagnosis/pilot_repair_20261207/` |
| 修复前的原实验结果 | `results/window_diagnosis/main/` |
| 结构依据、图2 | `results/week1/structural/` |
| 第三周定量依据、图3/4 | `results/week3/quantitative/` |
| 仅查看现有结果 | `python3 -B tools/project.py status` |
| 核对文件 | `python3 -B tools/project.py verify` |

## 重跑当前全量窗口实验及收尾分析

在原bms Python环境、项目根目录执行下列命令。命令会写输出，建议另指定复现目录以保留参考结果；三个命令须使用同一目录。

```bash
python -B experiments/run_main_window_diagnosis.py --output results/window_diagnosis/full_reproduction
python -B experiments/summarize_window_diagnosis.py --output results/window_diagnosis/full_reproduction
python -B tools/close_window_experiments.py --output results/window_diagnosis/full_reproduction
```

使用完整原始数据、第二周OCV、第三周model-v1及Cycle3协方差、pilot排除起点；收尾脚本还会比对已审阅小批结果。该脚本会生成离线解释用的反事实，不会重标阈值，不会运行在线实验。命令不加`--paper`，以免额外运行次要在线检测。

只做数值与回归检查：

```bash
python -B -m unittest tests.check_window_repair tests.check_diagnosis_refactor
python -B -m tests.check_week3_distinguishability
```

## 结论范围

核心线索仍为结构→定量→验证。边界是已知故障起点、真实健康记录上模型差分故障注入得到的离散经验能力，不能当作真实内短路实测或普遍物理极限。MSO1不能单独区分健康与电流偏置；偏置判决以已知两类目标故障之一发生为条件。

0℃、25℃ UDDS一小时未标定，US06长窗口缺失或不足；0℃ UDDS半小时1000Ω结果受高度重叠起点和健康背景影响；完整限制见全量报告。首次安装环境、其他系统或跨电芯泛化没有因此获得验证。

当前只更新原MSO1方案，未引入其他诊断方案；原结果和图片保留，未上传GitHub。依赖清单保留原版本。

## 已完成的可选补充

真正MSO2及温度CUSUM补充报告：[SUPPLEMENT_REVIEW.md](results/window_diagnosis/supplement_mso2_online_20261207/SUPPLEMENT_REVIEW.md)。主MSO1窗口结论不变。MSO2完成了正确残差构造和敏感性检查，但部分反推SOC越出模型支持域，不能宣称MSO2全工况有效或并入主隔离器。

在现有macOS bms环境重跑补充（输出为另一个复现目录）：

```bash
mkdir -p results/window_diagnosis/optional_reproduction/online
python -B experiments/run_true_mso2_supplement.py --input results/window_diagnosis/full_repair_20261207 --output results/window_diagnosis/optional_reproduction/mso2
python -B experiments/run_online_diagnosis_comparison.py --input results/window_diagnosis/full_repair_20261207 --output results/window_diagnosis/optional_reproduction/online
python -B tools/summarize_mso2_online.py --input results/window_diagnosis/full_repair_20261207 --output results/window_diagnosis/optional_reproduction
python -B -m unittest tests.check_true_mso2 tests.check_window_repair tests.check_diagnosis_refactor
```

补充不改变窗口判决。温度CUSUM误报率与检出率单独报告，不与已知起点窗口隔离率混用。新MSO2使用当拍实测温度查电阻参数表，温度预测仍独立积分；MSO5明确单列。
