# 四区画布集中保存与分区直线叠加

> 合并接口更新：本文数值、ROOT路径及旧参数布局保留作历史条件说明；当前四个入口及运行顺序见[统一分析说明](../../../../../../macro/microtpc/charge/study/sample_library/README.md)。旧的分步命令已撤下，新运行输出到`cut_1percent/merged/`。

日期：2026-10-28。按用户要求，峰值—ne、积分—ne、峰值—积分、邻/中心三类比值二维主图全部叠加原始位置四区直线；四区总画布也存入对应未分区主ROOT。X/Y及各读出路、求和组合分别处理，计14个主文件、45个二维子图。

## 显示约定

- 黑虚线：All，全样本拟合。
- 蓝：区域0，x0<0.60 mm、y0<0.60 mm。
- 绿：区域1，x0≥0.60 mm、y0<0.60 mm。
- 紫：区域2，x0<0.60 mm、y0≥0.60 mm。
- 橙：区域3，x0≥0.60 mm、y0≥0.60 mm。

主图保留全样本二维记录及原数值标注，新增图例与四区线；线只显示在对应拟合使用的横轴范围，不向更高峰值或电荷区域外推。一维分布继续作为分布显示，不加直线。原始逐记录树、分组均值、协方差和已有拟合结果均保留。

## 拟合口径

1. 峰值—ne、积分—ne：直接复用已有各区域12个正ne电荷组均值的GLS直线，不重新更改标定、分组或拟合。黑虚线同样复用原全样本GLS；四条区域线的点数和SEM来自各自区域，不能只比较χ²大小判断位置作用。
2. 峰值—积分：直接复用已有同源逐记录OLS，全样本及四区均包含原来保留的ne0、零峰值和负积分。
3. 三类比值二维图：新增逐记录、自由截距OLS，只拟合当前主图可见窗口：峰值比[0,1)、积分比[−1,1)、ne[0,1000)。全样本黑线也按同一窗口重新拟合；因此这些线描述显示主体，不代表全部原始极端比值。完整原始比值及范围外计数仍保留。四区对应小图也增加该区直线及拟合记录数/参数。

以上均为描述性对照，不应用波形或电荷修正，不以直线形式证明原始关系严格线性。不同图族的GLS/OLS与筛选口径如上，不混同。

## 主ROOT与四区画布

目录：`analysis_simulation/result/microtpc/charge/study/sample_library_residual/tau50ns/dt25ns/`。

|文件族（X/Y各一份）|主画布|同文件四区画布|
|---|---|---|
|`[total_]signal_peak_vs_avalanche_{X,Y}.root`|`signal_peak_vs_avalanche`|`channel_N_quadrants`，新增从四区对照汇总复制|
|`[total_]signal_integral_vs_avalanche_{X,Y}.root`|`signal_integral_vs_avalanche`|`channel_N_quadrants`，新增从四区对照汇总复制|
|`[total_]signal_peak_vs_integral_{X,Y}.root`|`signal_peak_vs_integral`|原有`channel_N_quadrants`保留|
|`neighbor_central_ratios_{X,Y}.root`|`peak_ratio_vs_integral_ratio`、`peak_ratio_vs_ne`、`integral_ratio_vs_ne`|原有对应的`*_neighbor_1_quadrants`、`*_neighbor_2_quadrants`保留并加区域直线|

单条X通道0为中心、1/2为左右邻、3/4为两条之间左右；单条Y通道0中心、1/2左右邻。总X通道0中心三路求和、1两条之间两路求和，总Y仅通道0。比值主画布左图左邻/中心，右图右邻/中心。四区画布上排区域0/1、下排2/3。

每个主文件新增`region_overlay_summary`，保存channel、region(−1=All,0..3=区域)、metric、intercept、slope、xmin、xmax、count。峰值/积分—ne的count为参与12组拟合的正ne记录总数；峰值—积分为原OLS逐记录数。比值文件metric=0比值相互关系、1峰值比—ne、2积分比—ne；channel=0左邻/中心、1右邻/中心，count是可见窗口内逐记录拟合数。其他文件metric=0。

## 查看区域作用

Y邻条的幅值/积分—ne主图中，低y的区域0/1与高y的区域2/3斜率明显不同，左右邻条的强弱方向相反。比值—ne图中同样可看到两类区域线的分离。中心条及总波形的区域线更接近。该展示支持比较位置响应，不单独归因于收集电荷或某一种输运机制。

## 运行与验证


先生成各自原分析结果及四区结果，再运行此宏。原分析宏重新生成ROOT会重建主画布，之后再次调用本宏恢复区域叠加。重复运行会替换同名线、图例和数值树，不累计重复图形；画布及其子pad同步使用唯一名称，通过直接子pad指针绘图，不嵌套复制子pad。

验证：重新打开全部14个主ROOT，核对165条复用的All/区域线参数与原GLS/OLS树完全一致；比值新增60组线用独立NumPy OLS重算参数和可见窗口内计数一致。检查45个主子图每格恰有5条线、一个图例，所有对应四区画布存在；比值四区每格一条拟合线。重复运行后再次核对未产生重复线/图例，ROOT重读及预览通过。临时调试、验证和预览文件清理。
