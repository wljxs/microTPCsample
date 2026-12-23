#include "../garfield_five_layer_heteroscedastic_validate_AIinit.h"

// 用训练观测波形标定的异方差模型验证同一发射层。max_entries=0 使用全部事例。
void garfield_five_layer_lcmv_heteroscedastic_validate_AIinit(const char* model_file, const char* validation_file,
                                                            const char* output_file, Long64_t max_entries = 0) {
    FiveLayer::validate_heteroscedastic(model_file, validation_file, output_file, max_entries, true);
}
