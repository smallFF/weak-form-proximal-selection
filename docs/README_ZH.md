# 代码包说明

本代码包对应论文 *Nonconvex Regularization for Weak-Form Sparse Identification
of Nonlinear Dynamics: Proximal Analysis and Model Assessment*，包含 MATLAB 算法实现、数值实验、
轻量验证测试以及论文结果所用的参考数据。

1.1.0 版的算法、固定实验配置、参考结果和绘图程序与当前论文对应，完整代码位于
本仓库的 `main` 分支。

建议从仓库根目录执行：

```matlab
setup_paths();
experiment_catalog()
run_experiment("scalar-proximal-selection", WriteArtifacts=false);
run("run_tests.m");
```

补充材料中的标量罚函数与近端映射图可由
`penalty_proximal_map_figures(WriteArtifacts=false)` 生成。

当前主图 1 和主图 6 可直接从随包数值记录重绘，输出目录须为新目录：

```matlab
reproduce_scalar_figure(fullfile(pwd, "local_runs", "scalar_figure"));
reproduce_ks_figure(fullfile(pwd, "local_runs", "ks_figure"));
```

默认最小二乘重拟合仅在选定支撑上求解。有限系数向量对应空支撑时，
重拟合结果为零模型，其残差平方和为 `sum(b.^2)`，模型复杂度为零。
BIC 的计算公式及输入输出规则见 `docs/REPRODUCIBILITY.md`。

`quick` 配置用于安装和流程检查；`full` 配置对应论文报告的实验规模，运行时间较长，
并要求显式指定新的输出目录。统一运行入口始终采用 `Overwrite=false`。
`run_tests.m` 只验证论文核心数值方法、实验配置和代表性快速流程；论文结果的完整
复现仍以相应的 `full` 实验入口为准。

方法简称中，`FD` 和 `WF` 分别表示有限差分和弱形式回归数据；`STLS`、`SR3`
和 `PG` 表示稀疏求解方法；末尾的 `L1`、`L0` 或 `ArcTan` 表示稀疏罚函数。
例如，`WF-PG-ArcTan` 表示在公共弱形式回归系统上采用 ArcTan 罚函数的近端梯度法。
Lorenz--96 恢复实验使用固定步长因子 0.95，PDE 与 Duffing 恢复实验使用 0.99；
三类实验的相对变化停止容差均为 `1e-6`。

PDE 场重建在拟合时间区间内评价；Duffing 终态势阱比较限于给定初始状态和有限评价时间。
扩展候选库结果保留了 47 个未满足停止准则的方程，原有系数矩阵未保存在参考文件中；
该文件提供模型指标和终止状态，不能用于逐元素系数相等性比较。

更详细的复现范围和论文—代码对应关系见 `docs/REPRODUCIBILITY.md` 与
`docs/PAPER_CODE_MAP.md`。
