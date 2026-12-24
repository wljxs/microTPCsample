#pragma once

#include "mask/bad_strip_mask_AIinit.h"
#include "model/data_model_AIinit.h"

#include <TMatrixD.h>
#include <TVector3.h>
#include <nlohmann/json.hpp>

#include <cmath>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

// 轻量 6 参数刚体平面探测器结构（替代原 Detector/Planar/DetectorFactory 继承体系）。
// 旋转矩阵约定：R = Rz(rz) * Ry(ry) * Rx(rx)，角度单位 rad，位置单位 mm。
struct PlaneGeometry {
  enum class Role { Tracker, DUT, DeConv, Ignored };

  int id = 0;
  std::string name;
  Role role = Role::Ignored;

  TVector3 base_pos;   // 名义位置 [mm]
  TVector3 base_rot;   // 名义欧拉角 [rad]
  TVector3 align_pos;  // 对齐平移修正 [mm]
  TVector3 align_rot;  // 对齐旋转修正 [rad]

  std::vector<int> readout_types;
  std::map<int, double> readout_pitch;  // type -> pitch [mm]
  std::shared_ptr<BadStripMask> bad_mask;

  // Tracker 算法配置（仅 tracker_AIinit.cpp 使用）
  double wf_noise_threshold = 40.;
  double wf_cfd_fraction = 0.1;
  double wf_saturation_level = 2000.;
  double wf_time_pitch = 25.;
  bool wf_has_min_time = false;
  double wf_min_time = 0.;

  int cl_max_gap = 0;
  int cl_min_size = 1;
  int cl_max_size = 10;
  bool cl_has_min_max_amp = false;
  double cl_min_max_amp = 0.;

  TVector3 Pos() const { return base_pos + align_pos; }
  TVector3 Rot() const { return base_rot + align_rot; }
  const TVector3& AlignPos() const { return align_pos; }
  const TVector3& AlignRot() const { return align_rot; }

  void SetAlignment(double dx, double dy, double dz, double drx, double dry, double drz) {
    align_pos.SetXYZ(dx, dy, dz);
    align_rot.SetXYZ(drx, dry, drz);
  }

  static TMatrixD RotationMatrixZYX(const TVector3& rot) {
    const double cx = std::cos(rot.X()), sx = std::sin(rot.X());
    const double cy = std::cos(rot.Y()), sy = std::sin(rot.Y());
    const double cz = std::cos(rot.Z()), sz = std::sin(rot.Z());
    TMatrixD R(3, 3);
    R(0, 0) = cz * cy;
    R(0, 1) = cz * sy * sx - sz * cx;
    R(0, 2) = cz * sy * cx + sz * sx;
    R(1, 0) = sz * cy;
    R(1, 1) = sz * sy * sx + cz * cx;
    R(1, 2) = sz * sy * cx - cz * sx;
    R(2, 0) = -sy;
    R(2, 1) = cy * sx;
    R(2, 2) = cy * cx;
    return R;
  }

  TVector3 LocalToGlobal(const TVector3& local_pos) const {
    const TMatrixD R = RotationMatrixZYX(Rot());
    const TVector3 g(R(0, 0) * local_pos.X() + R(0, 1) * local_pos.Y() + R(0, 2) * local_pos.Z(),
                     R(1, 0) * local_pos.X() + R(1, 1) * local_pos.Y() + R(1, 2) * local_pos.Z(),
                     R(2, 0) * local_pos.X() + R(2, 1) * local_pos.Y() + R(2, 2) * local_pos.Z());
    return g + Pos();
  }

  TVector3 GlobalToLocal(const TVector3& global_pos) const {
    const TMatrixD R = RotationMatrixZYX(Rot());
    const TVector3 p = global_pos - Pos();
    return TVector3(R(0, 0) * p.X() + R(1, 0) * p.Y() + R(2, 0) * p.Z(),
                    R(0, 1) * p.X() + R(1, 1) * p.Y() + R(2, 1) * p.Z(),
                    R(0, 2) * p.X() + R(1, 2) * p.Y() + R(2, 2) * p.Z());
  }

  TVector3 GlobalDirToLocal(const TVector3& global_dir) const {
    const TMatrixD R = RotationMatrixZYX(Rot());
    return TVector3(R(0, 0) * global_dir.X() + R(1, 0) * global_dir.Y() + R(2, 0) * global_dir.Z(),
                    R(0, 1) * global_dir.X() + R(1, 1) * global_dir.Y() + R(2, 1) * global_dir.Z(),
                    R(0, 2) * global_dir.X() + R(1, 2) * global_dir.Y() + R(2, 2) * global_dir.Z());
  }

  GlobalHit CalcHitFromTrack(const Track& track) const {
    const TVector3 rot = Rot();
    const double cx = std::cos(rot.X()), sx = std::sin(rot.X());
    const double cy = std::cos(rot.Y()), sy = std::sin(rot.Y());
    const double cz = std::cos(rot.Z()), sz = std::sin(rot.Z());
    TVector3 normal(cz * sy * cx + sz * sx, sz * sy * cx - cz * sx, cy * cx);
    normal = normal.Unit();

    const TVector3 origin(track.bx, track.by, 0.);
    const TVector3 dir = TVector3(track.kx, track.ky, 1.).Unit();
    const double denom = dir.Dot(normal);
    if (std::fabs(denom) < 1e-12) return GlobalHit();
    const double t = (Pos() - origin).Dot(normal) / denom;
    if (t < 0.) return GlobalHit();
    return origin + t * dir;
  }
};
