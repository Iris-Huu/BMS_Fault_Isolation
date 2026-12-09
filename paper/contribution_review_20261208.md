# 是否值得继续写：阶段性贡献审查

日期：2026-12-08。本文是定向文献核对与项目证据审查，不是系统综述，也不构成“首次”证明。实验计算完成不等于论文贡献已经成立。当前先暂停扩写正文，收紧主张后再判断投稿定位。

## 一、现在能下的判断

原来的宽泛主张不足以作为主要创新：电热结构诊断、温度辅助短路诊断、短路焦耳热以及考虑不确定性的定量诊断均有前人工作。不能把这些内容包装成首次发现。

可以继续评估的较窄问题是：在无健康参照电芯、两类候选故障、有限窗口和指定不确定性模型下，温度通道带来多少额外区分能力；简单设计准则何时接近完整计算，何时偏离。

现有实验为这个问题提供了模型条件下的证据，但尚不能单凭本轮检索确认贡献充分或保证投稿成功。最需要老师判断的是：相对最近邻文献，这种设计分析与验证的组合是否满足目标会议要求，而不是再增加几组相似仿真。

## 二、补充文献首轮核对

下表区分摘要核对与全文关键段落核对。摘要未提到某项内容，不等于全文没有做；不能据此认定研究空白。

| 编号 | 文献与来源 | 已核对范围 | 对本研究的约束 |
|---|---|---|---|
| L1 | Cheng, D’Arpino, Rizzoni, *Optimal Sensor Placement for Multifault Detection and Isolation in Lithium-Ion Battery Pack*, IEEE TTE 8(4), 4687–4707, 2022. [DOI](https://doi.org/10.1109/TTE.2021.3137462)；[公开预印本](https://arxiv.org/abs/2008.10533v3) | 正式发表元数据/摘要；预印本v3的式(20)、单体系统Table IV | 三传感器单体结构可隔离已有先例；本项目结构分析应作为模型确认。正式版与预印本题名不同，不能把预印本表号直接冒充正式版表号。 |
| L2 | Dey, Mohon, Pisu, Ayalew, *Sensor Fault Detection, Isolation, and Estimation in Lithium-Ion Batteries*, IEEE TCST 24(6), 2141–2149, 2016. [DOI](https://doi.org/10.1109/TCST.2016.2538200)；[作者稿](https://ecal.berkeley.edu/satadru/papers/Dey_Battery_Sensor_Fault_Diagnosis.pdf) | 摘要及作者稿方法关键段落 | 电热模型诊断电流、电压、温度传感器故障已有研究，不能把电热残差诊断本身视为创新。 |
| L3 | Xiong, Yu, Shen, Lin, Sun, *A Sensor Fault Diagnosis Method for a Lithium-Ion Battery Pack in Electric Vehicles*, IEEE TPEL 34(10), 9709–9718, 2019. [DOI](https://doi.org/10.1109/TPEL.2019.2893622) | 出版社摘要 | 摘要明确采用无故障温度传感器辅助区别传感器故障与电芯故障；“温度有帮助”不足以建立新意。 |
| L4 | Dey, Perez, Moura, *Model-Based Battery Thermal Fault Diagnostics: Algorithms, Analysis, and Experiments*, IEEE TCST 27(2), 576–587, 2019. [DOI](https://doi.org/10.1109/TCST.2017.2776218)；[作者机构页面](https://its.berkeley.edu/publications/model-based-battery-thermal-fault-diagnostics-algorithms-analysis-and-experiments) | 机构页面完整摘要 | 热模型、观测器和鲁棒阈值已有先例；本轮未据摘要推断其是否处理本文同一故障对。 |
| L5 | Zhang, Hu, Deng, Lin, *Model-Based Multi-Fault Diagnosis for Lithium-Ion Battery Systems*, SAE 2022-01-7034. [出版社](https://saemobilus.sae.org/papers/model-based-multi-fault-diagnosis-lithium-ion-battery-systems-2022-01-7034) | 出版社完整摘要 | 电热结构分析、滤波残差与CUSUM已有组合；不能把既有方法全部描述为必须改变电压测量拓扑。 |
| L6 | Zhang, Hu, Y. Liu, Lin, W. Liu, *Multi-fault Detection and Isolation for Lithium-Ion Battery Systems*, IEEE TPEL 37(1), 971–989, 2022. [DOI](https://doi.org/10.1109/TPEL.2021.3098445)；[作者上传稿页面](https://www.researchgate.net/publication/354776128_Multi-fault_Detection_and_Isolation_for_Lithium-Ion_Battery_Systems) | 作者上传论文首页、摘要和拓扑方法说明 | 交错电压测量、滤波残差与样本熵用于多故障区分；应说明本文不使用此类拓扑冗余，不能直接比较性能。 |
| L7 | Bhaskar et al., *Short circuit detection in lithium-ion battery packs*, Applied Energy 380, 125087, 2025. [作者机构摘要](https://pure.psu.edu/en/publications/short-circuit-detection-in-lithium-ion-battery-packs/)；[DOI](https://doi.org/10.1016/j.apenergy.2024.125087) | 作者机构完整摘要、出版社检索内容 | 利用电芯间漏电流比较处理电流偏差等干扰。其15 Ω、两小时验证涉及3P22S系统外接短路，不能当作单体真实内短路结果直接对比。 |
| L8 | Jia, Brancato, Giglio, Cadini, *Enhancing Lithium-ion Battery Safety: Analysis and Detection of Internal Short Circuit basing on an Electrochemical-Thermal Modeling*, PHME 8(1), 2024. [出版社](https://papers.phmsociety.org/index.php/phme/article/view/4035)；[全文](https://papers.phmsociety.org/index.php/phme/article/download/4035/2422) | 摘要、全文式(1)及方法关键段落 | 式(1)明确含 V²/RISC 短路产热；短路焦耳热不是本项目新提出的物理机制。 |

## 三、直接影响定位的其他近邻

- Jia, Brancato, Giglio, Cadini, *Temperature enhanced early detection of internal short circuits in lithium-ion batteries using an extended Kalman filter*, Journal of Power Sources 591, 233874, 2024. [DOI](https://doi.org/10.1016/j.jpowsour.2023.233874)。摘要及公开作者库论文已核对：联合电压和表面温度、滞回状态及短路状态进行估计。本文不能主张首次用温度改善短路诊断；是否已有相同环境有界设计预算，仍需针对全文逐项比较。
- Wang et al., *Model-based structural isolation of concurrent electro-thermal faults for eVTOL battery systems*, Green Energy and Intelligent Transportation 5(3), 100399, 2026. [出版社](https://www.sciopen.com/article/10.1016/j.geits.2026.100399)。出版社摘要已核对：电热结构与MSO诊断仍有新近工作；不应把MSO应用本身当成贡献。
- Hu, He, Wei, Li, *Disturbance-Immune and Aging-Robust Internal Short Circuit Diagnostic for Lithium-Ion Battery*, IEEE TIE 69(2), 1988–1999, 2022. [作者机构](https://research.chalmers.se/en/publication/531062)；[DOI](https://doi.org/10.1109/TIE.2021.3063968)。机构摘要强调极化动态与测量干扰鲁棒性。不能概括为所有电压方法均依赖电荷累计，或无法识别弱短路；“干扰”一词也不能直接等同于本文常值电流偏置。
- Eriksson, Krysander, Frisk, *Using quantitative diagnosability analysis for optimal sensor placement*, 2012. [作者稿](https://www.fs.isy.liu.se/en/Publications/Articles/SAFE_12_DE_EF_MK.pdf)。摘要及故障集合距离部分已核对：结构分析不计噪声/不确定性、需要定量诊断的思路已有基础。本文使用KL或似然比本身不是新方法。相关2013 Automatica论文的正文公式仍待逐式核对。
- Feng, Weng, Ouyang, Sun, *Online internal short circuit detection for a large format lithium ion battery*, Applied Energy 161, 168–180, 2016. [DOI](https://doi.org/10.1016/j.apenergy.2015.10.019)；[作者稿](https://websites.umich.edu/~racelab/static/Webpublication/2016-ENERGY-XuningF.pdf)。已核对其电路/能量平衡模型的检测案例；文中不同电阻数值来自其自身实验设定，不能拿来直接声称本项目更优。

TI原始资料：[bq27545-G1 datasheet, SLUSAT0E, May 2018](https://www.ti.com/lit/ds/symlink/bq27545-g1.pdf)，§8.4.1.4、印刷页18。原文说明在RELAX模式比较SOC推算的自放电电流与实测平均电流，按一小时间隔测量自放电率，可支持单串应用动机。该段没有说“电流偏置导致产品误报内短路”；后者只能是额外模型分析假设，不能伪装成厂商结论。

核对陷阱：Cheng正式发表论文的一个ResearchGate页面附载了另一篇混合电动飞机结构诊断论文。该附件不能用于确认正式版Table IV。当前明确使用预印本v3的证据。

## 四、已有实验到底证明了什么

| 证据 | 可以支持的表述 | 不能支持的表述 |
|---|---|---|
| 0.35 ℃环境界、1800 s、100 Ω：温度GLR配对识别20/22，电压GLR 1/22，健康误判均0/22 | 在相同健康背景、相同窗口和指定两类检验器下，温度方法在这一模型注入条件下有明显优势 | 实际内短路检出率90.9%；温度普遍优于所有电压方法；真实误报概率为零 |
| 均值先验准则与完整联合KL的相对误差中位数：600/1800/3600 s为28.5%/7.0%/3.8% | 简化准则在所评估的长窗口更接近完整计算；短窗口近似误差较大 | 所有窗口预测准确；该准则是普遍物理极限；完整KL等同经验GLR性能 |
| R2逐窗预测与判决对照 | 可审查指定模型下准则与窗口检验的一致和偏差 | 在线能取得同窗健康背景b0；一致率等于短路识别率 |
| 同一记录/同窗长不重叠，标定评价分离 | 减少原协议因高度重叠和阈值口径不一致带来的问题 | 消除了相关性；获得多电芯独立重复；解决了模型与注入同源问题 |

结果来源：

- [R1/R2](../results/window_diagnosis/required_revision_20261208/R1_R2_REVIEW.md)
- [R3/R4](../results/window_diagnosis/design_voltage_revision_20261208/R3_R4_REVIEW.md)

最实质的局限：全部故障是同一电芯健康实测背景上的模型差分注入，预测与注入共享基础模型；参考初始状态、已知起点、仅两类候选故障限制了应用范围；一小时组只有6个有阈值评价窗，部分健康标定仅1—3窗。MSO1对电流读数偏置不敏感，但也不能单独区分健康与偏置。不能声称已完成在线自动检测—隔离系统。

## 五、继续或停止扩展的判断点

1. 先请老师审定研究定位：是否接受“特定模型下的可区分条件与热通道设计分析”，而非新型通用诊断器。附上最近邻与结果限制，不能只发识别率。
2. 如果认可这一定位，可据现有结果写范围明确的初稿；下一步优先解释准则的假设、推导和失败条件，统一图表，避免重复加模块或堆仿真。
3. 如果老师要求独立验证来排除同模型自证，应先约定最小补强方案及时间成本，例如独立生成模型的预设参数失配。该检验仍不等于真实短路验证；不能预先保证会通过。
4. 如果老师认为上述范围与目标会议不匹配，应调整投稿定位或时间，保留代码与分析成果，而不是继续扩大结论。

进度口径：R1—R4可用数据计算已完成；W2的8篇补充文献已做首轮摘要/关键段落核对，部分正式版正文和最接近文献的逐项差异仍待补；W1全文修订、最终论文排版及版本冻结未完成。本轮没有修改实验数值、追加实验、提交或上传GitHub，也没有代发老师消息。
