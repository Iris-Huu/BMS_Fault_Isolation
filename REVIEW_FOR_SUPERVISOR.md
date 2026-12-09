# 修订实验审阅入口

## 12月8日修订方案：R1—R4阶段结果

新版计算使用不重叠窗口与统一健康标定；旧结果保留在后文，不与新统计混用。

- [R1/R2报告](results/window_diagnosis/required_revision_20261208/R1_R2_REVIEW.md)：选入128个按窗长计的评价窗口，127个具备健康阈值；逐窗准则预测、温度压力测试及置信区间已计算。0℃ UDDS一小时组未标定。
- [R3/R4报告](results/window_diagnosis/design_voltage_revision_20261208/R3_R4_REVIEW.md)：先验温升分辨要求、目标电阻与环境精度对照、仅电压KL与同窗电压GLR已计算。
- [审阅图与图注](results/window_diagnosis/revision_figures_20261208/README.md)：PNG预览与PDF；当前为审阅图，最终论文3图3表仍需统一整理。

0.35℃环境界下，半小时100Ω的配对识别为温度GLR 20/22、电压GLR 1/22，双方健康误判均0/22。这里的成功要求故障窗判为短路且同窗健康不误判。数据来自同一电芯的健康记录加模型差分故障响应，不能视为真实短路或独立电芯重复。

先验均值准则与完整联合KL的相对误差中位数：600/1800/3600秒分别约28.5%/7.0%/3.8%（环境界0.35℃，仅统计范围内有限根）。长窗口较接近，短窗口的近似误差必须保留。R2一致率含正确的否定预测，不等于短路识别率。

独立读回检查包括32条温度分数、21条约束最小二乘电压分数、896行工程逆算；原始结果表、模型及协方差哈希已核对。本阶段不改变旧数据、旧结果或冻结参数。

文献与贡献审查见[阶段审查](paper/contribution_review_20261208.md)：8篇补充文献已做首轮摘要/关键段落核对，但不能据此证明首次创新。电热结构可隔离、温度改善诊断和短路焦耳热均有先例；当前候选贡献应收窄为指定不确定性与有限窗口下的设计分析及条件验证。

尚未完成：W1全文按新主线修订、部分正式版正文及最近邻文献差异核对、最终论文排图排表、全新环境复现与最终版本冻结；R5/R6可选补充未执行。是否继续按当前定位投稿，需结合上述局限由导师评估。

## 12月7日旧协议与历史结果

本次按反馈修复原MSO1窗口检验，保留“结构→定量→验证”的研究主线。下列结果来自单电芯真实健康记录上的模型差分故障注入；不是制造真实内短路的硬件试验。窗口起点已知，重叠起点不是独立电芯重复。

## 建议阅读顺序

1. [修复后全量报告](results/window_diagnosis/full_repair_20261207/FULL_REVIEW.md)：范围、全部经验边界及限制。
2. [图6：预测与经验边界](results/window_diagnosis/full_repair_20261207/figure6_prediction_vs_injection.pdf)、[PNG预览](results/window_diagnosis/full_repair_20261207/figure6_prediction_vs_injection.png)。
3. [隔离正确率](results/window_diagnosis/full_repair_20261207/isolation_performance.csv)、[健康误判](results/window_diagnosis/full_repair_20261207/healthy_false_isc.csv)、[覆盖与标定](results/window_diagnosis/full_repair_20261207/coverage.csv)。
4. [健康温度背景与预测差异的代表窗审计](results/window_diagnosis/full_repair_20261207/representative_gap_audit.csv)。这是离线解释，未用于调阈值或提高报告正确率。
5. [真正MSO2与在线温度CUSUM补充](results/window_diagnosis/supplement_mso2_online_20261207/SUPPLEMENT_REVIEW.md)。

## 按反馈完成的修改

| 反馈 | 当前实现 |
| --- | --- |
| 温度方法曾误用电压残差 | `src/online_detection.py`明确使用MSO1温度残差，电压基线独立 |
| MSO5曾被当作MSO2 | 主隔离已移除残差z值比较；新MSO2位于`src/mso2.py`，MSO5单列 |
| 300秒隔离窗过短 | 故障起点后600/1800/3600秒窗口 |
| 与第3周定量分析对应 | 同源Cycle3有色协方差；当前预测匹配MSO1温度统计量与标定环境界；原V+T预测另存 |
| 环境与短路两种解释 | 有界环境偏移，对比有界环境偏移＋非负短路产热的GLR |
| 健康标定 | Δa和阈值来自健康数据；Trise一小时另用健康拟合零故障Gaussian分位核查零阈值 |
| 主实验收窄 | ISC为10/30/100/300/1000Ω，偏置为±10/25/50/100mA；同窗健康对照保留 |
| 25℃环境输入 | 使用对应试验前静置温度代理 |
| 在线检测为次要 | 窗口隔离为主，在线结果单独报告 |

## 主要结果与结论定位

- 全量可用数据：4284条评分、306个健康配对窗；已审阅小批的1540条记录与全量一致。
- Trise一小时：10Ω、30Ω配对正确均20/20，100Ω为19/20，300Ω及1000Ω均0/20，健康误判0/20。
- 10℃、25℃ UDDS半小时：100Ω均20/20，300Ω均0/20。
- 经验边界要求至少20个有效起点、配对正确率≥90%，从10Ω起连续通过；这是测试档位上的方法能力，不是精确或统一的物理极限。
- 0℃、25℃ UDDS一小时未标定；US06部分长窗口缺失或不足20次。0℃ UDDS半小时远边界受到健康背景及高度重叠起点影响，不作普遍能力声明。
- MSO2数学构造和理想模型检查通过，但真实背景上有555条反推SOC越域记录；要求健康对照也在支持域后，3626条可作域内敏感性描述。未建立MSO2分类器，未并入主隔离器。
- 温度CUSUM：45.2886小时健康曝光、26次报警，观测误报率0.5741次/小时；ISC配对检出343/600，中位延迟383秒；偏置配对检出0/960。未验证报警触发的端到端隔离链。

论点2：热通道在部分长静置条件下提供关键可区分信息，但能力受环境、模型误差和窗口限制。

论点3：验证工况特定的经验隔离范围，并分析其与保守预测的差异。名义KL、实际标定GLR的Gaussian参照和注入正确率不是同一判据，分别报告。

## 代码、历史与复现

- [运行导航](START_HERE.md)给出主实验、收尾分析、MSO2及在线补充命令。
- 主入口：`experiments/run_main_window_diagnosis.py`；不加`--paper`可避免自动重跑次要在线实验。
- 12项检查：`python -B -m unittest tests.check_true_mso2 tests.check_window_repair tests.check_diagnosis_refactor`。
- 原`results/window_diagnosis/main/`、小批与归档用于追溯；当前论文性能应读取`full_repair_20261207/`，不可混用旧数字。
- 本次Git提交包含代码、图表、逐次结果和必要的历史源码快照。原始MAT、逐行processed数据、本地备份、缓存和运行日志不上传。浏览报告无需运行环境；完整重跑需按README取得原始数据并保持数据路径，不能宣称新电脑无需配置即可复现。
- 原数据输入清单中部分文件位于Git忽略的数据目录，缺少这些数据时`tools/project.py verify`的输入核对会报告缺失，不代表源码或结果表损坏。
- 部分既有文件仅由LF变为CRLF。为保持实验检查点的字节哈希，本次保留其原始字节；审阅功能改动时可使用GitHub隐藏空白差异选项。`.gitattributes`禁止自动换行转换，以便克隆后保留校验字节。

![图6预览](results/window_diagnosis/full_repair_20261207/figure6_prediction_vs_injection.png)
