# 计算代码导航

项目首页：[START_HERE.md](../START_HERE.md)。本目录定义计算方法；实验入口负责选择数据、标定与保存结果。

| 文件 | 职责 |
| --- | --- |
| `io.py` | MAT 数据读取、字段与电流方向统一 |
| `model.py` | 数值 2RC 电模型、热模型及故障响应 |
| `structural_model.py` | 符号参考模型与故障方程 |
| `structural.py` | 结构可检测性、可隔离性、MSO、故障签名矩阵 |
| `calibration.py` | 电气与热参数辨识 |
| `ocv.py` | OCV 处理 |
| `noise.py` | 噪声统计及相关工具 |
| `preparation.py` | 数据准备、时序与来源核查、哈希等公共工具 |
| `distinguishability.py` | 故障灵敏度、有色协方差、KL 距离和预测边界 |
| `inject.py` | 传感器偏置与模型差分半合成注入 |
| `diagnoser.py` | 电压／温度残差、CUSUM、MSO1 窗口 GLR |
| `protocol.py` | 数据字段、窗口、故障扫描、随机种子及阈值的共享定义 |
| `experiment_data.py` | 冻结输入、模型参数、重采样、参考轨迹及噪声因子 |
| `window_diagnosis.py` | MSO1 窗口特征与健康窗标定 |
| `online_detection.py` | 正式温度 CUSUM、在线基线及报警事件 |
| `evaluation.py` | 只读配对审计、性能和边界汇总 |
| `output_paths.py` | 输出目录创建、复用与路径检查 |

符号参考模型与数值模型用途不同。不能把结构可隔离性直接视为实际诊断成功率。

正式诊断的数据、窗口、在线检测和评价模块只依赖 `src/`，不导入 `experiments/`。历史实现保存在 `archive/legacy_diagnosis/`，不进入正式依赖图。

`online_detection.traces()` 从构造时就把 `thermal_cusum` 定义为 MSO1 温度残差，不再由上层脚本替换旧电压字段。CSV 方法名保持不变，以便核对既有结果。

可选补充 `mso2.py`：从电压、SOC及2RC状态反推电芯电流，以 `Icell-yi` 得到带符号候选漏电流，并将 `is_hat*v` 计入产热；电阻用当拍实测温度查表。该模块不修改MSO1主流程，反推SOC越域必须单独标注，未建立新的分类器。
