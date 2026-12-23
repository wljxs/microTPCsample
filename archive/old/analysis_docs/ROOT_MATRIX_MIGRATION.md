# ROOT 矩阵运算

`analysis` 的公共算法、Garfield 分析、实验分析脚本及 toy/扫描程序已统一使用
`TMatrixD`、`TVectorD`。几何旋转使用 `TRotation` 和 `TVector3`，不再依赖 Eigen。

- `DeconvBaseMatrix` 返回 `TMatrixD`。
- NNLS、Lasso、Tikhonov、二维 TV 和回卷积接口接收 ROOT 矩阵。
- NNLS 主动集流程保留，被动集最小二乘改用 `TDecompSVD`；Lasso 的正规方程
  也使用 SVD 求解。二维 TV 的目标函数、预条件、更新步骤和停止条件保持原定义。
- GLS 通过 `TDecompChol` 解线性方程，显式检查分解及求解状态。
- 协方差外积累计直接使用 ROOT `Rank1Update`，对角矩阵通过 `TMatrixDDiag` 填写。
- ROOT 矩阵赋值前需先 `ResizeTo`。`IsFinite` 检查数值元素，不能用仅表示存储状态的
  ROOT `IsValid` 替代。

构建及独立数值测试：

测试包含原 Eigen 实现记录的 NNLS/Lasso/Tikhonov 数值参照、非负边界、二维 TV
零正则与缺失条处理、支持集重拟合、软阈值和 GLS。非正定协方差拒绝测试会打印一条
ROOT 分解错误，这是预期的拒绝路径。

迁移时还对照了双条无噪声、双条加噪、单条无噪声各 400 个已有事件，比较逐条电荷、
标定协方差和径迹树，采用相对容差 1e-6、绝对容差 1e-7。矩阵求解器不同，不能保证
逐位相同；二维 TV 的测试输入上观察到约 2.2e-5 的最大绝对差异，包括接近零的 TV
诊断量，电荷系数差异约几倍 1e-6。正式历史结果没有重算或覆盖。
