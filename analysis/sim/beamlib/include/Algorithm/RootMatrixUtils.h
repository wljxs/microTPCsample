#pragma once

#include <TMatrixD.h>
#include <TMatrixDSym.h>
#include <TVectorD.h>
#include <TDecompChol.h>
#include <TDecompSVD.h>
#include <algorithm>
#include <cmath>

namespace AnalysisUtils {
// ROOT validity flags describe storage, so check finite numerical entries separately.
inline bool IsFinite(const TMatrixD& matrix) {
    return std::all_of(matrix.GetMatrixArray(), matrix.GetMatrixArray() + matrix.GetNoElements(),
                       [](double value) { return std::isfinite(value); });
}
inline bool IsFinite(const TVectorD& vector) {
    return std::all_of(vector.GetMatrixArray(), vector.GetMatrixArray() + vector.GetNrows(),
                       [](double value) { return std::isfinite(value); });
}
}
