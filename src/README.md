# 共享计算模块

- `model.py`、`ocv.py`：数值电热模型与OCV。
- `structural_model.py`、`structural.py`、`structural_variants.py`：符号模型与R5。
- `experiment_data.py`、`io.py`、`preparation.py`：数据、冻结参数和协方差接口。
- `diagnoser.py`、`window_diagnosis.py`：温度残差与有界环境GLR。
- `design_baseline.py`、`revision_validation.py`、`distinguishability.py`：工程准则、电压基线及可区分度。
- `protocol.py`：共享数值常量；旧协议默认输出路径保留，复现时显式传入输出目录。
- 其余模块用于参数标定、噪声、注入、评价及可选在线/MSO2补充。

本轮整理不改变这些数值模块。当前文件与原结果依赖由 `tools/verify_repository.py` 及核心检查验证。
