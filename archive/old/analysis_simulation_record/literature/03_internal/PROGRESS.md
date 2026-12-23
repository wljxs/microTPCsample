# 进度与接续记录

## 2026-12-16

[94 页纯文献综述](../microTPC_literature.pdf)与[源码](../microTPC_literature_source.zip)单列。含模拟结果的 102 页稿留在本目录。Windows 的 Gemini 任务和三份交接压缩包已移到 exchange。查找历次文件见[整理清单](../FILES.csv)。

## 2026-12-15

**双向审查完成，已形成[阶段综合与验证提案](../02_reviews/cross_review/SYNTHESIS.md)。** 12 月 15 日收到 Gemini 反审三份原件。双 20° 的角度误差展宽原因未定，暂缓改 A。下一步拟先核对存量逐事例结果，待研究条件确认。

Gemini 第二轮四份原件在 `C:\Users\Administrator\Desktop\分析\TRD\microTPC\调研`，保持原位，见[输入指纹](../02_reviews/cross_review/inputs.csv)。第一轮[粘贴原件](../02_reviews/gemini_round1/original.txt)已在本仓库归档。未取得完整检索及上下文，独立性未验证。

Windows 根目录为 `C:\Users\Administrator\Documents\ChatGPT\microTPC`，在本机 WSL 对应 `/mnt/c/Users/Administrator/Documents/ChatGPT/microTPC`。下表用相对该目录的路径。未收到的路径为建议归档名。

|阶段|状态|产物及缺口|
|---|---|---|
|1|已回查主要分支|早期背景漏列若干研究，见下方索引。不同入口尚未统一配对|
|2|已收到并抽查|research_round1/synthesis/review.md、synthesis/papers.csv、audit/review.md，均在 research_round1 下。19 条原始记录，组内合并为 17 项|
|3|已收到并对照代码|research_round2 下的 review.md、papers.csv、diagnostics.md、audit/review.md。27 条新增记录，另列复用 10 项。未跨轮逐篇核验，不能将各表行数相加当作独立论文数|
|4|已收到，部分核查|本仓库同级 gemini_round1/，28 条链接，未逐篇验证|
|5|已收到三组现象分析|Word 与 Markdown 分版保留，PDF 26 页，CSV 54 条|
|6|书目初并|[134 条来源](../02_reviews/cross_review/sources.csv)归入[126 个候选条目](../02_reviews/cross_review/catalog.csv)，附[Word 映射](../02_reviews/cross_review/docx_map.csv)。仍有元数据冲突|
|7|双向完成|[本侧审查](../02_reviews/cross_review/REVIEW.md)与[反审](../02_reviews/cross_review/gemini/Gemini_review_Codex.md)，[29 条回指](../02_reviews/cross_review/reverse_map.csv)|
|8|部分核查|已核 D1 式 53、模拟分层和拟合权重。T3 图 7.17、同算法角度实证等仍未核齐|
|9|阶段综合完成|[13 项判断与机制假设](../02_reviews/cross_review/SYNTHESIS.md)，随原文核查更新|
|10|待确认|先用已有两份 ROOT 结果做角度误差配对，详见综合末节|
|11|未执行|无新增模拟、求解或逐事例统计|

## 下次接续时的代码索引

- [单电子共用定义](../../../macro/microtpc/charge/singleelectron/README.md)、[Y 位置与电荷联动](../../../macro/microtpc/charge/singleelectron/data/position_charge/README.md)、[共享观测量](../../../macro/microtpc/charge/singleelectron/data/library_xy_features/README.md)、[联合定位](../../../macro/microtpc/charge/singleelectron/data/library_xy_pos_gls/README.md)。
- [发射 Y 分档模板](../../../../simulation_dlc560/templates/README.md)、[固定 A 校正](../../../macro/microtpc/charge/track1/study/position_covariance/README.md)、[观测 Y 选档](../../../macro/microtpc/charge/track1/study/observed_y_phase/README.md)。
- [未知角度结果](../../../macro/microtpc/charge/track1/study/phase_het_gls/README.md)、[二维拟合实现](../../../macro/microtpc/charge/track1/study/phase_het_gls/unknown_angle_2d_profile/garfield_track1_unknown_angle_2d_profile_AIinit.C)、[逐条重心拟合入口](../../../macro/microtpc/track/garfield_track_analysis_dlc560_AIinit.C)。

## 接续时追加

日期、阶段、输入版本、实际核查、结果路径、失败或未核查、下一步及需确认项。收到 Gemini 文件时先查上述 Windows 根目录，保留原件。

## 2026-12-14 材料交付

已在 Windows 根目录创建 Gemini_round1.txt 与 Gemini_round2.txt，各自包含背景及当轮任务。已核对两份副本与仓库正文一致。本次仅准备任务文件。研究者已确认 Gemini 此前有研究结果，先核查原件。

## 2026-12-15 专题研究综述

已整理[研究报告](microTPC_review.md)和[可编辑 Word 版](microTPC_review.docx)。第 1 节补入十档 A 试验，第 2–3 节综述原文与误差传播，第 4–7 节分开讨论单电子、固定 A、已知角度和未知角度结果，第 8 节列出文献与所有项目数据来源。已检查内部路径、Word 结构和关键数值。未重跑模拟或配对统计，未新增研究条件。

## 2026-12-15 逐篇文献调研

[逐篇报告](../04_archive/01_early/microTPC_papers.md) · [Word](../04_archive/01_early/microTPC_papers.docx) · [可筛选表](../04_archive/01_early/microTPC_papers.csv)。旧目录 21 条加补充 3 份，24 个题名、方法、结果、适用边界和链接已跨格式核对。06、18、19 依据摘要。第 17 条已通过 LMU 论文图 7.17 的图注及相邻文字核实双高斯宽度和占比的变化方向，更新早先未取到原图时的判断，未读图取数。第 12 条 CERN 报告的自由电荷点拟合与第 13 条实机聚类及 XP 估计需分别引用。没有新增模拟或事件统计。

## 2026-12-15 公式与计算步骤版

保留原逐篇调研。新增[可离线阅读的公式版](../04_archive/01_early/microTPC_equations.html)、[Word 版](../04_archive/01_early/microTPC_equations.docx)、[Markdown 源文](../04_archive/01_early/microTPC_equations.md)。沿用 24 个编号。补查 06 全文图 12，18、19 限于摘要。另附矩形垫积分、两层反演和角度局部投影推导。核对 24 个文献链接与原表一致，Word 和 HTML 均含 53 组独立公式，含行内公式共 279 个数学对象。用误差函数核算教学示例，未复算论文数据或项目事例，未在桌面 Word 逐页验排。

## 2026-12-15　装置对照与 LaTeX 专题综述

已生成 [44 页 PDF](../04_archive/01_early/microTPC_survey.pdf) 与 [单文件 XeLaTeX 源码](../04_archive/01_early/microTPC_survey.tex)。图形均由 TikZ 绘制，不依赖原论文图片。第 3 页为装置索引，第 15 页为逐篇索引。24 份主要材料另加两份补充装置资料，区分原型、装机模块、模拟几何与同系列资料。文献 18 和 19 的方法细节仍受限于公开摘要。已重复编译，逐页渲染并抽查图表、附录公式与目录，确认 41 个书签、26 个不同的外部文献目标及内链可解析。未逐图数字化或复算原论文，未变更模拟代码与研究条件。

## 2026-12-15　按时间排列的原图与创新点综述

保留前版。新增 [53 页 PDF](../04_archive/02_chronology/microTPC_chronology.pdf) 与 [XeLaTeX 源码和原图摘录](../04_archive/02_chronology/microTPC_chronology_source.zip)。第 2 至 3 页为时间轴，第 4 页对照标准公式和论文贡献。沿用 01 至 24，新增 25 至 32，前版两份辅助资料改标 S1、S2。35 幅原图或局部摘自 30 份 PDF。18、19 仅核至摘要。06 依据 arXiv:2410.00048v2 图 13 和式（3）后正文，三组增益分辨率渐近值更新为 0.092、0.120、0.093，四区共享比不变。

重复编译并逐页渲染，抽看版面，核对 67 个编号公式环境、51 个书签与 34 个不同来源链接目标，检查内链页码及压缩包完整性。公式含原式整理、标准关系及另行推导，未逐图数字化或复算实验数据。未改模拟。

## 2026-12-15　九章综合综述与旧目录核查

新增 [91 页综合综述](../04_archive/03_integrated/microTPC_integrated.pdf)、[XeLaTeX 与图源包](../04_archive/03_integrated/microTPC_integrated_source.zip)、[126 条候选去向](../04_archive/03_integrated/microTPC_coverage.csv)。沿用前版 32 条，增补 22 条，共 54 份主要材料及两份补充资料。旧目录中 29 条沿用，22 条新增，71 条保留候选，4 条待核。U070 的题名与文章号不符，U119（P53）无可靠题名。部分条目限于摘要、报告或书目。第 10 至 11 页比较 Attié 局域拟合和 Jagfeld 分段 GEM 原图，第 12 至 15 页比较已报告结果并提出研究判断。

核查 51 幅原图摘录、102 个编号公式环境、88 个书签，重复编译并逐页渲染、抽看图文和目录，核对内链页码和 ZIP 完整性。临时环境缺少 hyperref 用于链接占位的 pzdr 字体度量，编译时借用 cmr10 的度量处理 1sp 空白，正文与公式字体配置不变。未重新核实全部候选全文，未重算项目事例或修改模拟。

## 2026-12-15 Antigravity 审稿后修订

保留 91 页原稿。新增 [102 页修订版](microTPC_revised.pdf)、[XeLaTeX 源码与审稿原件](microTPC_revised_source.zip)、[逐项回复](review_response.md)、[132 条文献记录](../01_sources/microTPC_revised_coverage.csv)和 [P3 汇总导出](P3_summary.csv)。增补 6 份材料与 6 幅原图，区分幅度投影、分层电荷误差与径迹表现。

核对 96 行已有统计量的二阶矩恒等式，未重跑模拟。XeLaTeX 重复编译，逐页渲染，核对 99 个书签、57 幅图件、内部链接目标和 ZIP 完整性。部分条目仍限于出版信息或摘要。
