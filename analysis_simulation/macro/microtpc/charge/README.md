# microTPC 电荷分析

| 分析 | 宏与说明 |
|---|---|
| 单电子波形、残差与电荷重建 | [singleelectron/](singleelectron/README.md) |
| 旧版单电子分析归档 | [旧宏与说明](../old/singleelectron/README.md) · [旧结果](../../../result/microtpc/old/singleelectron/README.md) |
| 径迹逐条、总波形电荷与相关研究 | [track/](track/README.md) |
| 抽样库波形与残差研究 | [study/sample_library/](study/sample_library/README.md) |

新版单电子和径迹电荷结果分别保存到 `analysis_simulation/result/microtpc/charge/singleelectron/`
和 `analysis_simulation/result/microtpc/charge/track/`。径迹电荷的配置位于
`analysis_simulation/config/microtpc/charge/track/`。

<details>
<summary>迁移中调整路径的代码和脚本</summary>

### 径迹电荷

- [track/garfield_charge_draw.C](track/garfield_charge_draw.C)，移动、调整相对头文件路径、更新宏、配置或结果路径
- [track/garfield_comparison.C](track/garfield_comparison.C)，移动、调整相对头文件路径、更新宏、配置或结果路径
- [track/garfield_comparison_test.C](track/garfield_comparison_test.C)，移动、调整相对头文件路径
- [track/garfield_strip_charge_analysis.C](track/garfield_strip_charge_analysis.C)，移动、调整相对头文件路径
- [track/garfield_total_charge_analysis.C](track/garfield_total_charge_analysis.C)，移动、调整相对头文件路径、更新宏、配置或结果路径
- [track/study/garfield_charge_correlation_comparison_AIinit.C](track/study/garfield_charge_correlation_comparison_AIinit.C)，移动、更新宏、配置或结果路径
- [track/study/garfield_charge_mean_comparison.C](track/study/garfield_charge_mean_comparison.C)，移动、调整相对头文件路径
- [track/study/garfield_charge_xy_combination_study.C](track/study/garfield_charge_xy_combination_study.C)，移动、调整相对头文件路径、更新宏、配置或结果路径
- [track/study/garfield_individual_strip_quintic_correction_AIinit.C](track/study/garfield_individual_strip_quintic_correction_AIinit.C)，移动、调整相对头文件路径、更新宏、配置或结果路径
- [track/study/garfield_individual_strip_residual_AIinit.C](track/study/garfield_individual_strip_residual_AIinit.C)，移动、调整相对头文件路径、更新宏、配置或结果路径
- [track/study/garfield_individual_strip_residual_shape_AIinit.C](track/study/garfield_individual_strip_residual_shape_AIinit.C)，移动、调整相对头文件路径、更新宏、配置或结果路径
- [track/study/garfield_strip_residual_integral_AIinit.C](track/study/garfield_strip_residual_integral_AIinit.C)，移动、调整相对头文件路径、更新宏、配置或结果路径
- [track/study/garfield_strip_residual_reconstruction_optimization_AIinit.C](track/study/garfield_strip_residual_reconstruction_optimization_AIinit.C)，移动、调整相对头文件路径、更新宏、配置或结果路径
- [track/study/garfield_strip_residual_shape_AIinit.C](track/study/garfield_strip_residual_shape_AIinit.C)，移动、调整相对头文件路径、更新宏、配置或结果路径
- [track/study/garfield_total_waveform_residual_shape_AIinit.C](track/study/garfield_total_waveform_residual_shape_AIinit.C)，移动、调整相对头文件路径、更新宏、配置或结果路径
- [track/study/garfield_waveform_mean_covariance_AIinit.C](track/study/garfield_waveform_mean_covariance_AIinit.C)，移动、调整相对头文件路径、更新宏、配置或结果路径
- [track/study/test/garfield_fixed_matrix_diagnostic.py](track/study/test/garfield_fixed_matrix_diagnostic.py)，移动、更新宏、配置或结果路径、更新调用路径
- [track/study/test/garfield_strip_response_diagnostic.C](track/study/test/garfield_strip_response_diagnostic.C)，移动、调整相对头文件路径

### 单电子

- [singleelectron/common/calibration/calibrate.C](../old/singleelectron/common/calibration/calibrate.C)，移动、更新宏、配置或结果路径
- [singleelectron/common/draw/draw.C](../old/singleelectron/common/draw/draw.C)，移动、调整相对头文件路径
- [singleelectron/common/gain/gain.C](../old/singleelectron/common/gain/gain.C)，移动、更新宏、配置或结果路径
- [singleelectron/common/plots/waveform_layout.C](../old/singleelectron/common/plots/waveform_layout.C)，移动、更新宏、配置或结果路径
- [singleelectron/common/prepare/prepare.C](../old/singleelectron/common/prepare/prepare.C)，移动、更新宏、配置或结果路径
- [singleelectron/library/gls/homoscedastic/garfield_regions_AIinit.C](../old/singleelectron/library/gls/homoscedastic/garfield_regions_AIinit.C)，移动、调整相对头文件路径、更新宏、配置或结果路径
- [singleelectron/library/ne/garfield_region_plots_AIinit.C](../old/singleelectron/library/ne/garfield_region_plots_AIinit.C)，移动、更新宏、配置或结果路径
- [singleelectron/library/ne/garfield_region_residual_AIinit.C](../old/singleelectron/library/ne/garfield_region_residual_AIinit.C)，移动、更新宏、配置或结果路径
- [singleelectron/library/ne/garfield_summaries_AIinit.C](../old/singleelectron/library/ne/garfield_summaries_AIinit.C)，移动、调整相对头文件路径
- [singleelectron/library/ne/garfield_waveforms_AIinit.C](../old/singleelectron/library/ne/garfield_waveforms_AIinit.C)，移动、调整相对头文件路径、更新宏、配置或结果路径
- [singleelectron/library/pca/garfield_regions_AIinit.C](../old/singleelectron/library/pca/garfield_regions_AIinit.C)，移动、更新宏、配置或结果路径
- [singleelectron/library/prepare/garfield_prepare_regions_AIinit.C](../old/singleelectron/library/prepare/garfield_prepare_regions_AIinit.C)，移动、更新宏、配置或结果路径
- [singleelectron/library/study/garfield_global_pca_AIinit.C](../old/singleelectron/library/study/garfield_global_pca_AIinit.C)，移动、调整相对头文件路径、更新宏、配置或结果路径
- [singleelectron/library/study/gls/heteroscedastic/garfield_quadratic_AIinit.C](../old/singleelectron/library/study/gls/heteroscedastic/garfield_quadratic_AIinit.C)，移动、调整相对头文件路径、更新宏、配置或结果路径
- [singleelectron/library/study/gls/homoscedastic/garfield_global_AIinit.C](../old/singleelectron/library/study/gls/homoscedastic/garfield_global_AIinit.C)，移动、调整相对头文件路径、更新宏、配置或结果路径
- [singleelectron/regional/gls/homoscedastic/garfield_regions_AIinit.C](../old/singleelectron/regional/gls/homoscedastic/garfield_regions_AIinit.C)，移动、调整相对头文件路径
- [singleelectron/regional/study/garfield_sampled_position_bias_AIinit.C](../old/singleelectron/regional/study/garfield_sampled_position_bias_AIinit.C)，移动、调整相对头文件路径、更新宏、配置或结果路径
- [singleelectron/strip/ne/ne_residual.C](../old/singleelectron/strip/ne/ne_residual.C)，移动、更新宏、配置或结果路径
- [singleelectron/strip/pca/ne_pca_scores.C](../old/singleelectron/strip/pca/ne_pca_scores.C)，移动、更新宏、配置或结果路径
- [singleelectron/strip/pca/ne_residual_pca.C](../old/singleelectron/strip/pca/ne_residual_pca.C)，移动、更新宏、配置或结果路径
- [singleelectron/strip/pca/ne_strip_pca_shape.C](../old/singleelectron/strip/pca/ne_strip_pca_shape.C)，移动、更新宏、配置或结果路径
- [singleelectron/total/fgls/lcmv/heteroscedastic/garfield_reconstruct_AIinit.C](../old/singleelectron/total/fgls/lcmv/heteroscedastic/garfield_reconstruct_AIinit.C)，移动、更新宏、配置或结果路径
- [singleelectron/total/fgls/lcmv/homoscedastic/garfield_reconstruct_AIinit.C](../old/singleelectron/total/fgls/lcmv/homoscedastic/garfield_reconstruct_AIinit.C)，移动、更新宏、配置或结果路径
- [singleelectron/total/fgls/ols/garfield_covariance_pca_AIinit.C](../old/singleelectron/total/fgls/ols/garfield_covariance_pca_AIinit.C)，移动、调整相对头文件路径、更新宏、配置或结果路径
- [singleelectron/total/five_layer/common/garfield_total_five_layer_reconstruction_AIinit.h](../old/singleelectron/total/five_layer/common/garfield_total_five_layer_reconstruction_AIinit.h)，移动、调整相对头文件路径
- [singleelectron/total/five_layer/fgls/lcmv/heteroscedastic/garfield_reconstruct_AIinit.C](../old/singleelectron/total/five_layer/fgls/lcmv/heteroscedastic/garfield_reconstruct_AIinit.C)，移动、更新宏、配置或结果路径
- [singleelectron/total/five_layer/fgls/lcmv/homoscedastic/garfield_reconstruct_AIinit.C](../old/singleelectron/total/five_layer/fgls/lcmv/homoscedastic/garfield_reconstruct_AIinit.C)，移动、更新宏、配置或结果路径
- [singleelectron/total/five_layer/fgls/ols/heteroscedastic/garfield_reconstruct_AIinit.C](../old/singleelectron/total/five_layer/fgls/ols/heteroscedastic/garfield_reconstruct_AIinit.C)，移动、更新宏、配置或结果路径
- [singleelectron/total/five_layer/gls/heteroscedastic/garfield_reconstruct_AIinit.C](../old/singleelectron/total/five_layer/gls/heteroscedastic/garfield_reconstruct_AIinit.C)，移动、更新宏、配置或结果路径
- [singleelectron/total/five_layer/gls/homoscedastic/garfield_pooled_AIinit.C](../old/singleelectron/total/five_layer/gls/homoscedastic/garfield_pooled_AIinit.C)，移动、更新宏、配置或结果路径
- [singleelectron/total/five_layer/gls/homoscedastic/garfield_reconstruct_AIinit.C](../old/singleelectron/total/five_layer/gls/homoscedastic/garfield_reconstruct_AIinit.C)，移动、更新宏、配置或结果路径
- [singleelectron/total/five_layer/ols/garfield_reconstruct_AIinit.C](../old/singleelectron/total/five_layer/ols/garfield_reconstruct_AIinit.C)，移动、调整相对头文件路径、更新宏、配置或结果路径
- [singleelectron/total/five_layer/response/garfield_mean_waveforms_AIinit.C](../old/singleelectron/total/five_layer/response/garfield_mean_waveforms_AIinit.C)，移动、更新宏、配置或结果路径
- [singleelectron/total/gls/heteroscedastic/garfield_quadratic_covariance_AIinit.C](../old/singleelectron/total/gls/heteroscedastic/garfield_quadratic_covariance_AIinit.C)，移动、更新宏、配置或结果路径
- [singleelectron/total/gls/heteroscedastic/garfield_reconstruct_AIinit.C](../old/singleelectron/total/gls/heteroscedastic/garfield_reconstruct_AIinit.C)，移动、调整相对头文件路径、更新宏、配置或结果路径
- [singleelectron/total/gls/homoscedastic/garfield_covariance_comparison_AIinit.C](../old/singleelectron/total/gls/homoscedastic/garfield_covariance_comparison_AIinit.C)，移动、调整相对头文件路径、更新宏、配置或结果路径
- [singleelectron/total/gls/homoscedastic/garfield_reconstruct_AIinit.C](../old/singleelectron/total/gls/homoscedastic/garfield_reconstruct_AIinit.C)，移动、调整相对头文件路径、更新宏、配置或结果路径
- [singleelectron/total/ne/ne_total_residual.C](../old/singleelectron/total/ne/ne_total_residual.C)，移动、更新宏、配置或结果路径
- [singleelectron/total/study/garfield_gaussian_noise_AIinit.C](../old/singleelectron/total/study/garfield_gaussian_noise_AIinit.C)，移动、更新宏、配置或结果路径
- [singleelectron/total/pca/garfield_scores_AIinit.C](../old/singleelectron/total/pca/garfield_scores_AIinit.C)，移动、更新宏、配置或结果路径
- [singleelectron/total/pca/garfield_shapes_AIinit.C](../old/singleelectron/total/pca/garfield_shapes_AIinit.C)，移动、更新宏、配置或结果路径
- [singleelectron/total/pca/ne_total_residual_pca.C](../old/singleelectron/total/pca/ne_total_residual_pca.C)，移动、更新宏、配置或结果路径
- [singleelectron/total/pca_correlation/ne_total_residual_correlation_pca.C](../old/singleelectron/total/pca_correlation/ne_total_residual_correlation_pca.C)，移动、更新宏、配置或结果路径

### 外部调用脚本

- [analysis_simulation/macro/simplesimulation/garfield_run_AIinit.C](../../simplesimulation/garfield_run_AIinit.C)，更新宏、配置或结果路径
- [presentation/gls_nnls_comparison_draft/build_presentation.py](../../../../presentation/gls_nnls_comparison_draft/build_presentation.py)，更新宏、配置或结果路径
- [presentation/singleelectron_report/build_singleelectron_report_AIinit.py](../../../../presentation/singleelectron_report/build_singleelectron_report_AIinit.py)，更新宏、配置或结果路径
- [presentation/singleelectron_report/build_singleelectron_root_canvas_AIinit.py](../../../../presentation/singleelectron_report/build_singleelectron_root_canvas_AIinit.py)，更新宏、配置或结果路径
- [presentation/singleelectron_report/repair_singleelectron_correlation_slide_AIinit.py](../../../../presentation/singleelectron_report/repair_singleelectron_correlation_slide_AIinit.py)，更新宏、配置或结果路径
- [simulation/result2/fixed_plane/voltage_scan/run_AIinit.sh](../../../../simulation/result2/fixed_plane/voltage_scan/run_AIinit.sh)，更新宏、配置或结果路径
- [simulation_dlc560/track/run_analysis_AIinit.sh](../../../../simulation_dlc560/track/run_analysis_AIinit.sh)，更新调用路径

</details>
