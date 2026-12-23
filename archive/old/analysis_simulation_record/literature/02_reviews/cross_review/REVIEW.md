# 双线文献合并与 Codex 侧审查 · 2026-12-15

**结论**　保留“多通道观测可携带漂移终点以外的信息”和“角度改变会影响权重适用性”两项假设。现有证据不能把双 20° 退化归给雪崩间空间电荷反馈，也不能据此认定要改 A 或 V。优先核查同一批已保存事件中误差展宽来自多数事例还是少数尾部。没有执行新统计或求解。

## 版本与书目

- Windows 原件根目录 G2 为 `C:\Users\Administrator\Desktop\分析\TRD\microTPC\调研`，C 为 `C:\Users\Administrator\Documents\ChatGPT\microTPC`。G1 为本仓库 [第一轮链接表](../gemini_round1/links.csv)。原文件哈希见 [inputs.csv](inputs.csv)，未改写原件。PDF 共 26 页，核对首尾和标题。Word 按正文与参考文献定位，PDF 用于检查排版。未逐式比对 PDF 的公式图。
- **Word 与 Markdown 是两个版本。** Word 的“现象三”强调中心条与邻条混合、层内随机到时、协方差与窗口。Markdown §3.2 把空间电荷自屏蔽列入主机制。不要将其倒填给 Word。原始提示词之外的上下文不可见，无法保证两轮完全独立。
- Word 文末 44 条。40 条按 URL 在 CSV 找到，另有 2 条按题名候选关联，分别与已有 P05、P14 重复。第 1 条为任务输入，第 5 条为 unknown_url。共涉及 CSV 中 40 个不同 ID。[docx_map.csv](docx_map.csv) 可按 Word 序号回查。正文上标、CSV 的 P 序号与 Markdown 中的方括号编号不可互换。
- [sources.csv](sources.csv) 保留 C1 17、C2 27、G1 28、G2 54、GM 8 项，共 134 条。GM 是 Markdown §6 的八个列名，含两条一行多作品的引用。Codex 第二轮的复用表没有重复计入。G1 只含网址提取结果，正文零散标识未全录。各表的阅读程度是来源自报。
- [catalog.csv](catalog.csv) 经保守归并为 126 个候选条目，5 项双方匹配、39 项仅 Codex、82 项仅 Gemini。按 arXiv 主编号、DOI 及题名作者核对，保留冲突，不按作者或主题相似强行合并。会议、手册、缺元数据和待核条目均留存。这里的计数不代表有效论文数或全面的交集。双方交集为 U003、U004、U005、U011、U012。
- P01 所列 DOI 与 [Dixit 出版页](https://www.sciencedirect.com/science/article/abs/pii/S0168900203026822) 冲突，U012 采用 10.1016/j.nima.2003.09.051。P03 所列 [DOI 对应 Riegler 原文](https://cds.cern.ch/record/2134903/files/10.1088_1748-0221_11_11_P11002.pdf) 标题与 CSV 不同，正文对应 U011，P03 作为 U070 暂不归并。P52 是乳腺癌生存分析，P53 缺题名，均不支撑探测器物理判断。G2 题名可回查的候选例子包括 [P05](https://arxiv.org/abs/2410.00048) 和 [P34](https://arxiv.org/abs/1407.7013)，未据题名推断实验增益。

## 关键分歧与复核

下列“Gemini”指已收到的报告主张。反向审查尚未返回。每条给出本侧判定、依据和仍缺的信息。

### A　观测 Y 为何可能胜过真值分档？部分支持

Word 提出严格单调重标不改变分位组。对严格递增函数、同一训练集、相同有效性规则和相同边界比较，这一点可直接由排序推出。[分位函数](../../../../macro/microtpc/charge/singleelectron/data/position_charge/PositionChargeGlsUtils_AIinit.h#L344) 取排序数组的整数索引，等于边界时分入高档。严格递减变换若不同时反转分位与边界规则，有限样本不保证精确同组。[观测 Y](../../../../macro/microtpc/charge/singleelectron/data/position_charge/reco_y_bin_gls/garfield_position_charge_reco_y_bin_gls_AIinit.C#L14) 只取位置有效的训练事件，[真值 Y](../../../../macro/microtpc/charge/singleelectron/data/position_charge/truth_y_bin_gls/garfield_position_charge_truth_y_bin_gls_AIinit.C#L14) 直接使用训练真值。两者都用训练分位边界。Markdown §1.1 暗示验证集也确定边界，需要纠正。

[原结果](../../../../macro/microtpc/charge/singleelectron/data/position_charge/README.md) 的 4430 个未见来源事例支持该子集有收益。未见来源约束不适用于全部其它实验。观测量可能编码雪崩共享、条距相位或与残差相关的涨落。汇总数不足以拆开三者。优先检查同源条件下的分档交叉表与边界、有效率，再讨论潜变量。

### B　81 维 X 定位在加噪后是否劣于重心？差值可见，因果未定

[五方法表](../../../../macro/microtpc/charge/singleelectron/data/library_xy_pos_gls/README.md) 在 5 ADC 下的共同成功集为 42160 条，32.58 与 32.18 μm 只差 0.40 μm。无噪集为 42140 条，跨条件未固定同一集合。信息下界不约束两个具体有偏估计量的先后，不能由此断言过拟合。x₀ 范围 0.56–0.64 mm，若均匀分布，仅猜中点的理论 RMSE 为 80/√12≈23.09 μm。该例提示核对测试集实际分布、先验和估计范围，不能把这个理论值当作已验证性能。建议用同一批事件同时检查常数基准和按增益分层的配对误差。

### C　斜入射使周期调制消失？有条件的近似

Word 的一阶谐波平均模型对均匀连续沉积给出幅度因子 |sin(πr)/(πr)|，r=层厚×tan(投影角)/条距。取 1 mm、20°、0.4 mm 时约 0.098。[代码层边界](../../../../macro/microtpc/charge/track1/study/phase_het_gls/unknown_angle_2d_profile/garfield_track1_unknown_angle_2d_profile_AIinit.C#L37) 的末层只有约 0.819 mm，同一近似下约 0.31。不能把每层都写成衰减九成，更不能从连续平均推出每个离散雪崩事例都自平均。[固定 A 对照](../../../../macro/microtpc/charge/track1/study/position_covariance/README.md) 直入射仅换 b 的总电荷改善明确。训练四分位不能保证验证每组恰好 1250 条。均值修正造成的验证 MSE 减少还含与原误差的交叉项，不能直接等同于真实物理偏置的方差。

### D　20° GLS 为何落后？支持展宽，否定当前模拟中的跨雪崩屏蔽归因

[径迹生成](../../../../../simulation_dlc560/track/microTPC_track_AIinit.C#L331) 从独立库脉冲按漂移时移线性相加。没有让先到雪崩产生的离子云改变后续雪崩的增益。单次脉冲中可能存在离子贡献，这不等于跨雪崩反馈。Markdown §3.2 的特定因果链不适用于该批回放。真实器件仍需独立检验。

[现有二维拟合](../../../../macro/microtpc/charge/track1/study/phase_het_gls/unknown_angle_2d_profile/garfield_track1_unknown_angle_2d_profile_AIinit.C#L254) 用直入射径迹的三条观测与五层真值回归 20 档模板，区别于单电子发射 Y 十档。每个方向混合三条各自的 27 维残差外积，未显式居中，除以 N−1，向 25I 收缩 50%，在七条重复同一白化块。不是三点时间块。若用相同 N−1 分母比较未居中和居中估计，收缩后差为 0.5 N/(N−1) m mᵀ。Codex 二轮的 0.5 m mᵀ 是总体矩或同用 N 分母的写法。

按[原汇总](../GEMINI_ROUND2.md)的四舍五入值，双20° 的角度 MSE（GLS−OLS）约为 X +1.796、Y +2.030 deg²，偏差平方变化约为 −0.083、−0.048 deg²。故差异由中心二阶矩增加主导，尚不能分出噪声、模型误差、窗口及宽尾。每个候选使用的观测窗可变。若只对减小窗口中的信号能量有利的候选比较残差，可能改变排序，需固定物理条复评。当前文件无逐候选量，求解失败可返回零电荷，不能从文件级成功推断所有事件成功。

[White 1982 定理 2.2](https://faculty.utrgv.edu/diego.escobari/teaching/Econ8370/Papers/White%281982%29Econometrica-Corey.pdf) 讨论一致性，不能推出 Markdown §6 所称严格 MSE 排序。代数反例：y=(q,δ)ᵀ，设计列 (1,0)ᵀ，工作协方差 diag(1,ε)，0<ε<1。误差全在小特征值方向，两种解仍同为 q。需检查误差在消去电荷后对几何参数的投影。

### E　先例范围

[U004，T2K §7.1](https://arxiv.org/pdf/2303.04481#page=22) 是 X 射线局域沉积的多垫拟合。[U089，§8.2](https://arxiv.org/pdf/2511.18650#page=25) 的性能流程包含聚类。二者不能拼成无聚类联合估角的验证。继续沿[第一轮会议线索](../gemini_round1/review.md)追踪同一算法的自由参数、条间相关模型和独立角度测试。

## 待接续

先取得 Gemini 对 Codex 的独立审查，保留原回复后再比较 A–E。优先补 U070、P53 和两轮未核引用。模拟侧已有角度对可查配对差与宽尾，候选窗、角度导数和失败标志需从输入复建或补跑。后续新筛选、重采样与复算先确认研究条件。
