# R5：温度测量和环境条件的结构分析

仅运行符号结构分析，不修改数值模型或参数。1=不可隔离；0=可隔离。

|模型|方程|未知量|方程数−未知量|MSO|目标故障对可隔离（mixed/int）|
|---|---:|---:|---:|---:|---|
|nonthermal|11|10|1|1|False/False|
|temperature_measurement_only|12|11|1|1|False/False|
|known_ambient|14|12|2|6|True/True|
|unknown_ambient_signal|14|13|1|1|False/False|
|unknown_ambient_constant|16|14|2|6|True/True|

未知常数环境用状态T_amb、导数dT_amb、dT_amb=0和微分约束显式表示；未知任意信号不添加常值约束。
结构可隔离不代表有限窗口内必能分开。恒定电压、恒定短路功率的简化静置热通道中，环境响应为1−exp(−t/τ)，单位短路电导响应为V²/hA倍的同一形状，符号恒等式检查通过。此结论不扩张为完整非线性电学系统在任何静置窗口都严格等价。
