#pragma once

#include "types.hpp"
#include <pcl/point_cloud.h>
#include <pcl/point_types.h>

// S >= voxel_s_thresh 이면 blob(dynamic) → 해당 voxel 제외
PCAResult computeVoxelPCA(const VoxelPoints &voxel);

// ── Idea 1: Pillar 전체 PCA ───────────────────────────────────────────────
PCAResult computePillarPCA(const PillarData &pillar);

// ── Idea 2: Per-voxel normal 일관성 ──────────────────────────────────────
//
//  각 voxel마다 local PCA → normal nv (λ_min eigenvector)
//  신뢰도 가중치 f(Nv) = 1 - exp(-3Nv / N_ref), f(N_ref) ≈ 0.95
//  sign 정렬 후 가중평균 normal n̄ 계산
//  θv = arccos(|nv · n̄|)
//  μ_θ = weighted mean(θv),  σ_θ = weighted std(θv)
NormalConsistency computeNormalConsistency(const PillarData &pillar,
                                           int use_weight,
                                           double n_ref);

// ── 최종 분류 ─────────────────────────────────────────────────────────────
//
//  1차: S < s_thresh          → Static 후보
//       S >= s_thresh         → DYNAMIC
//
//  2차: σ_θ > sigma_thresh    → DYNAMIC (normal 방향 불일치)
//       μ_θ <= mu_thresh      → PLANAR  (normal 방향 수렴, 평면)
//       μ_θ >  mu_thresh      → CORNER  (static이지만 elevated mean angle)
Label classifyPillar(const PCAResult       &pca,
                     const NormalConsistency &nc,
                     const ClassifyParams   &params);

// ── 분류 결과 ─────────────────────────────────────────────────────────────
//  cloud 와 intensity 는 같은 인덱스로 대응하는 병렬 배열이다.
//  출력 PCD 타입을 params.output_point_type 으로 고를 수 있어야 하므로
//  (0=x y z rgb, 1=x y z intensity) 클래스 색과 원본 intensity를 저장
//  시점까지 함께 들고 다닌다. 분류 자체는 intensity를 전혀 사용하지 않는다.
struct ClassifiedCloud
{
    pcl::PointCloud<pcl::PointXYZRGB>::Ptr cloud;
    std::vector<float>                     intensity;
};

// ── 전체 pillar 순회 → 색상 포인트 클라우드 생성 ─────────────────────────
// per-pillar 천장 판정 + 통합 필터링
ClassifiedCloud classifyAllPillars(
    const std::unordered_map<PillarKey, PillarData, PillarKeyHash> &pillar_map,
    const ClassifyParams &params,
    float floor_z_ref,
    int &out_planar_count,
    int &out_corner_count,
    int &out_voxel_dynamic_count,   // voxel PCA 필터 제거
    int &out_pillar_min_count,      // n_pillar_min 미만 제거
    int &out_pillar_dynamic_count,  // pillar PCA/normal 유효성 제거
    int &out_span_dynamic_count,    // k_span 기반 제거 (너무 낮은 pillar)
    int &out_fill_dynamic_count,    // sandwich pillar 내 bot/top 외 voxel 제거
    int &out_voxel_corner_count,    // PLANAR 벽 pillar 내 빨간색 voxel corner 포인트 수
    int &out_wall_pillar_count,     // per-voxel corner 탐지 대상 벽 pillar 수
    int &out_corner_refined_count); // [신규] 2D self-gate로 corner→planar 정정된 포인트 수

// ── Geometric primitive map (per-class voxel filter) ─────────────────────
//
//  분류 완료된 색상 클라우드(classified)에서 살아남은 voxel을 클래스별로 모아
//  voxel마다 geometric primitive 1개를 생성한다.
//   - 기하(방향·residual)는 분류 voxel(voxel_size) 스케일의 캐시 PCA 재사용
//       surface: normal = u3,        residual = λ3 / Σλ
//       corner : direction = u1,     residual = (λ2+λ3) / Σλ
//   - 위치(centroid)만 클래스별 v_store 해상도로 리샘플 (재PCA 없음)
//  출력은 PointXYZRGBNormal 2종(surface/corner):
//   XYZ=centroid, RGB=클래스 색, Normal=u3 또는 u1, curvature=residual
void buildPrimitiveMaps(
    const pcl::PointCloud<pcl::PointXYZRGB>::Ptr &classified,
    const std::unordered_map<VoxelKey, VoxelPoints, VoxelKeyHash> &voxel_map,
    const ClassifyParams &params,
    pcl::PointCloud<pcl::PointXYZRGBNormal>::Ptr &surface_primitives,
    pcl::PointCloud<pcl::PointXYZRGBNormal>::Ptr &corner_primitives,
    int &out_surface_count,
    int &out_corner_count,
    int &out_rejected_count);
