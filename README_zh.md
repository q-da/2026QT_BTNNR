# QT-BTNNR MATLAB 程序

本文件夹整理了当前论文使用的联合块算法、所需函数、第三方工具及实验入口。
原始程序与论文文件均未改动。英文 README 给出了完整接口和运行说明。

## 快速运行

在 MATLAB 中切换到本文件夹，执行：

```matlab
setup_qtbtnnr;
demo_qtbtnnr;       % 无需视频数据的例子
smoke_test;         % 原始四变量更新与优化实现的一致性检查
```

已按 MATLAB R2023a 整理。主求解器无需 QTFM、GPU、MEX 或 .NET；
视频读取后的缩放、SSIM、FSIM 需要 Image Processing Toolbox。
控制实验、构造的截断实验及四元数独立核查需要附带的 QTFM，入口会自动加载它。

## 内容

- `src`：当前联合块求解器、优化内核、参数表、数据读取、指标和图片输出。
- `experiments`：六视频、参数敏感性、COIL100、控制实验、截断实验、局部恢复条件、规模与耗时实验。
- `third_party/fsim`：FSIM 工具，保留原作者的许可及版权说明。
- `third_party/qtfm`：QTFM 原分发包，保留 GPL 及文档许可。
- `reproducibility`：COIL100 的观测/验证掩码，代码来源与校验清单。
- `data`：数据放置说明。视频和 COIL100 图片没有重复打包。
- `tests`：小规模一致性、谱算子和依赖检查。

主实验运行 `run_videos`；单组示例为 `run_videos(1,5)`，即 Bus、50% 采样。
`run_sensitivity('mu')` 和 `run_sensitivity('rank')` 分别运行两种参数实验。
`run_objects(false)` 使用正文最终选定的参数；`run_objects(true)` 重新验证选择参数。
其余实验命令见英文 README。正式全尺寸实验计算量较大，默认不会自动启动。

主实验采用外层最多 50 次，每轮内层最多 100 次，其余参数沿用论文。
模型的 mu 等于帧数乘原程序参数表中的 muInput。主目标始终为联合块奇异值尾和，
没有改回普通傅里叶切片尾和。程序用原始 FFT 计算等价块谱，理论仍采用沿第三模的
单位四元数傅里叶变换，相关阈值和伴随比例已在入口中对应处理。

输出放入 `results`，包括 MAT、CSV 及相应 FIG/PNG/EPS 图片。重复执行会跳过已经完整
保存的单组主实验；中断的未完成单组会从头运行。计时采用可移植的 MATLAB tic/toc。

此包没有指定作者代码的统一开源许可证；第三方许可已保留，详见
`THIRD_PARTY_NOTICES.md`。上传前可由作者补充自己的许可证。
当前仅完成本地整理，没有执行 GitHub 上传。
