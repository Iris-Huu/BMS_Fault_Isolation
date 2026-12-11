# 项目工作入口

## 最新入口：12月10日老师反馈修订

请先读[最新报告](results/window_diagnosis/supervisor_revision_20261210/SUPERVISOR_REVIEW.md)和[R5结构结果](results/window_diagnosis/supervisor_revision_20261210/r5/R5_REVIEW.md)。主结果包括`performance.csv`、`healthy_false_isc.csv`、`engineering_precision_summary.csv`和`prior_vs_empirical_r50.csv`。阈值按环境正端点Gaussian零假设重标；工程表使用热响应形状分辨率。R2同窗背景一致率仅作闭式核对，不是独立预测验证。

```bash
python -B experiments/recalibrate_saved_revision.py --output results/window_diagnosis/supervisor_reproduction
python -B experiments/run_structural_variants.py --output results/window_diagnosis/supervisor_reproduction/r5
python -B tools/finalize_supervisor_revision.py --output results/window_diagnosis/supervisor_reproduction
python -B -m unittest tests.check_supervisor_revision tests.check_required_revision tests.check_design_baseline tests.check_window_repair
```

上述流程重建健康标定模板，不重跑故障注入。需要原始MAT及既有R1—R4分数/灵敏度文件。R6不做。下文为12月9日及更早历史，旧阈值和20/22等统计不再作为当前论文数字。

注意：`tools/project.py status/verify`及`CODE_VERSION.json`仍服务于12月7日和更早检查点，不是R1—R4新版结果验收入口；不能把它们的旧版输出当作当前论文数字。新版结果以本页R1/R2、R3/R4报告为准。

12月9日已建立[数值文件冻结清单](results/window_diagnosis/numerical_freeze_20261209/manifest.json)，并保存[中文结论草稿](paper/conclusion_zh_20261209.md)。源码与参数换行恢复为R1—R4运行时字节，11项检查通过。清单记录的是建立时的本地状态；后续导航文档可更新，数值结果须另行核对。新环境完整复现、最终投稿图表尚未完成。

## 12月8日修订方案：R1—R4计算结果

- [R1/R2报告](results/window_diagnosis/required_revision_20261208/R1_R2_REVIEW.md)：不重叠窗口、统一标定、逐窗预测及温度压力测试。
- [R3/R4报告](results/window_diagnosis/design_voltage_revision_20261208/R3_R4_REVIEW.md)：先验工程对照与同窗电压GLR基线。
- [新版审阅图入口](results/window_diagnosis/revision_figures_20261208/README.md)：识别率对比、预测对照、名义边界与工程预算；PNG和PDF同时提供。
- 新协议选入128个按窗长计的评价窗，127个有健康标定阈值。0℃ UDDS一小时组仍未标定，不计正式判决；不同窗长与幅值复用同一电芯记录。
- R1—R4可用数据计算及读回检查已完成；W2已完成8篇补充文献首轮摘要/关键段落核对，部分正式版正文和最近邻差异仍待补；W1全文修订尚未完成；R5/R6未执行。
- [贡献与局限审查](paper/contribution_review_20261208.md)：区分已有研究、当前证据与尚未成立的主张；现阶段先审定论文定位，再扩写正文。
- 新结果与下述12月7日旧协议结果分目录保存；写新版论文时不可混用两套统计。

```bash
python -B experiments/run_required_revision.py --output results/window_diagnosis/required_revision_reproduction
python -B tools/review_required_revision.py --output results/window_diagnosis/required_revision_reproduction
python -B experiments/run_design_voltage_revision.py --input results/window_diagnosis/required_revision_reproduction --output results/window_diagnosis/design_voltage_reproduction
python -B tools/review_design_voltage_revision.py --output results/window_diagnosis/design_voltage_reproduction
```

以下为12月7日旧协议与历史复现入口。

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
