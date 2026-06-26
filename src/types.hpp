#pragma once

#include <Eigen/Dense>
#include <vector>
#include <unordered_map>
#include <cstdint>
#include <limits>

// ──────────────────────────────────────────────
//  Voxel 좌표 (i, j, k)
// ──────────────────────────────────────────────
struct VoxelKey
{
    int64_t i, j, k;
    bool operator==(const VoxelKey &o) const
    {
        return i == o.i && j == o.j && k == o.k;
    }
};

struct VoxelKeyHash
{
    // XOR + 대형 소수 곱셈 기반 해시 (modulo 제거)
    // - 기존: (((k * P) % M + j) * P) % M + i  → modulo 2회 (느림)
    // - 현재: 각 축을 독립 소수로 곱한 뒤 XOR  → modulo 0회
    //   (PCL OctoMap 등에서 쓰이는 표준 3D voxel 해시 패턴)
    size_t operator()(const VoxelKey &v) const
    {
        size_t h = static_cast<size_t>(v.i) * 73856093u;
        h ^= static_cast<size_t>(v.j) * 19349663u;
        h ^= static_cast<size_t>(v.k) * 83492791u;
        return h;
    }
};

// ──────────────────────────────────────────────
//  Pillar 좌표 (i, j)
// ──────────────────────────────────────────────
struct PillarKey
{
    int64_t i, j;
    bool operator==(const PillarKey &o) const { return i == o.i && j == o.j; }
};

struct PillarKeyHash
{
    // XOR + 대형 소수 곱셈 기반 해시 (modulo 제거)
    // - 기존: (j * P) % M + i  → modulo 1회
    // - 현재: i, j 독립 소수 곱 후 XOR  → modulo 0회
    size_t operator()(const PillarKey &p) const
    {
        size_t h = static_cast<size_t>(p.i) * 73856093u;
        h ^= static_cast<size_t>(p.j) * 19349663u;
        return h;
    }
};

// ──────────────────────────────────────────────
//  Voxel 하나의 포인트 묶음 (per-voxel PCA용)
// ──────────────────────────────────────────────
struct VoxelPoints
{
    int64_t                      k_index; // voxel의 k 인덱스 (높이 방향)
    std::vector<Eigen::Vector3f> points;

    // Voxel PCA는 span filter와 normal consistency에서 반복 참조된다.
    // mutable cache로 const 경로에서도 한 번만 계산해 재사용한다.
    mutable bool pca_computed = false;
    mutable bool pca_valid    = false;
    mutable double lambda1 = 0.0, lambda2 = 0.0, lambda3 = 0.0;
    mutable Eigen::Vector3d normal    = Eigen::Vector3d::Zero(); // λ_min eigenvector (surface normal, u3)
    mutable Eigen::Vector3d direction = Eigen::Vector3d::Zero(); // λ_max eigenvector (edge direction, u1)
};

// ──────────────────────────────────────────────
//  Pillar 데이터
//  - point_count : pillar 전체 포인트 수
//  - voxels      : voxel_map이 소유한 voxel을 가리키는 포인터 목록
// ──────────────────────────────────────────────
struct PillarData
{
    size_t point_count = 0;
    std::vector<const VoxelPoints *> voxels;
};

// ──────────────────────────────────────────────
//  분류 레이블
//  PLANAR       : 흰색  — 천장/바닥/벽 (mu 낮고 sigma 낮음)
//  STRONG_CORNER: 빨간색 — 벽-벽/벽-바닥 교선 (mu 낮고 sigma 높음)
//  CORNER       : 파란색 — 일반 corner (mu 높음)
//  DYNAMIC      : 제거
// ──────────────────────────────────────────────
enum class Label : uint8_t
{
    DYNAMIC       = 0,
    PLANAR        = 1,
    CORNER        = 2,
    // STRONG_CORNER = 3,
    SKIP          = 4
};

// ──────────────────────────────────────────────
//  Pillar 전체 PCA 결과 (Idea 1)
// ──────────────────────────────────────────────
struct PCAResult
{
    double lambda1 = 0, lambda2 = 0, lambda3 = 0;
    double S = 1.0;   // sphericity  = λ3/λ1
    double L = 0.0;   // linearity   = (λ1-λ2)/λ1
    double P = 0.0;   // planarity   = (λ2-λ3)/λ1
    Eigen::Vector3d n_min = Eigen::Vector3d::Zero(); // 최소 eigenvalue의 eigenvector (surface normal)
    bool   valid = false;
};

// ──────────────────────────────────────────────
//  Normal 일관성 결과 (Idea 2)
// ──────────────────────────────────────────────
struct NormalConsistency
{
    double mu_theta    = 999.0;  // 평균 각도 편차 [rad]
    double sigma_theta = 999.0;  // 표준편차 [rad]
    std::vector<double> theta_v;    // per-voxel theta값 (voxels와 같은 순서로 저장)
    std::vector<uint8_t> theta_valid; // 해당 voxel의 theta/PCA 성공 여부
    bool   valid       = false;
};

// ──────────────────────────────────────────────
//  파라미터
// ──────────────────────────────────────────────
struct ClassifyParams
{
    // ---- 전처리: RANSAC 바닥 보정 -------------------
    // z축을 실제 수직 방향과 정렬
    // 0 = 사용 안 함
    // 1 = 전체 포인트 중 z 하위 N% 로 RANSAC 바닥 평면 추정
    int    use_floor_align     = 1;
    float  floor_ransac_thresh = 0.05f;  // [m] RANSAC inlier 거리
    float  floor_z_percentile  = 10.0f; // [%] 바닥 후보 포인트 비율
    int    floor_ransac_iters  = 1000;  // RANSAC 반복 횟수

    // ---- Voxel 단위 dynamic 필터링 ------------------
    // per-voxel PCA로 S = λ3/λ1 계산
    // S >= voxel_s_thresh 인 voxel은 동적 객체로 판단 → pillar에서 제외
    // 0 = 사용 안 함, 1 = 사용
    int    use_voxel_filter    = 0;
    double voxel_s_thresh      = 0.05;  // 이 이상이면 blob → dynamic voxel

    // ---- 천장 존재 여부 판정 (RANSAC) -----------------
    // z값 상위 N% 포인트로 RANSAC → 후보 평면의 normal n_ceil 추정
    // |n_ceil · ẑ| >= ceiling_parallel_thresh 이고 inlier 비율이 충분하면
    //   → ceiling_exists = true (바닥과 평행한 천장 존재)
    // 그렇지 않으면 → ceiling_exists = false (주차장 등 천장 없음)
    float  ceiling_z_percentile    = 10.0f; // [%] 천장 후보 포인트 비율 (z 상위)
    float  ceiling_ransac_thresh   = 0.05f; // [m] RANSAC inlier 거리
    int    ceiling_ransac_iters    = 1000;  // RANSAC 반복 횟수
    double ceiling_parallel_thresh = 0.95;  // |n_ceil · ẑ| 기준
    double ceiling_inlier_ratio_min = 30.0; // [%] inlier 비율 최소 기준

    // ---- [실험용] 천장 없는 환경 시뮬레이션 ------------
    // floor alignment 완료 후 z 상위 N% 포인트를 제거하여
    // 천장이 없는 것처럼 만듦. 주차장 등 실외 테스트 용.
    // 0 = 사용 안 함 (원본 유지)
    // 1 = 사용 (z 상위 N% 제거)
    int    simulate_no_ceiling        = 0;
    float  ceiling_cut_percentile     = 20.0f; // [%] 제거할 z 상위 비율

    // ---- k_span 필터 + Sandwich 필터 ----------------
    // k_span < H_min_voxel 인 pillar → 전체 제거 (노이즈/낮은 물체)
    //
    // 천장 있음 (ceiling_exists=true):
    //   fill_ratio <= fill_ratio_thresh 인 pillar에 sandwich 필터 적용
    //   bot voxel: α_bot >= horiz_normal_thresh → 보존 (바닥)
    //   top voxel: α_top >= horiz_normal_thresh → 보존 (천장)
    //   나머지 voxel: 모두 제거
    //
    // 천장 없음 (ceiling_exists=false):
    //   fill_ratio 조건 사용하지 않음. 모든 pillar 대상.
    //   k_min 제외한 voxel들의 φ_v = arcsin(α_v) 로 mean/std 계산
    //     φ_mean < phi_mean_thresh AND φ_std < phi_std_thresh:
    //       → 벽/기둥 pillar → 전체 보존
    //     그 외:
    //       → 동적/혼합 pillar → k_min 만 α 로 체크 후 나머지 제거
    int    use_span_filter       = 0;
    int    H_min_voxel           = 10;   // 최소 k_span (voxel 단위)
    int    use_low_object_filter = 1;    // 바닥 부착 낮은 객체/gap 아래 component 제거
    double height_min            = 0.2;  // local floor 기준 바닥 부착 판단 높이 [m]
    int    gap_min_voxel         = 3;    // 이 이상 빈 voxel gap이면 아래 component 제거 후보
    double fill_ratio_thresh     = 0.5;  // 이 이하면 sandwich 구조로 판단 (천장 있음)
    double horiz_normal_thresh   = 0.8;  // α = |n̂ · ẑ| 이 이상이면 수평면 → 보존
                                         // 권장 시작값: 0.8 (약 37° 이내)

    // ---- local floor 대비 수평 voxel 높이 필터 -------
    // 단일 voxel pillar 또는 span/fill 필터에서 바닥/천장 후보로 살아남은
    // 수평 voxel이 주변 bottom voxel median보다 일정 높이 이상이면 제거한다.
    int    use_floor_height_filter = 0;
    int    floor_height_radius     = 3;   // 주변 탐색 반경 (pillar grid 단위)
    double floor_height_max        = 0.5; // local floor 대비 허용 높이 [m]

    // ---- [천장 없음 분기] φ 통계 기반 벽 pillar 판정 ---
    // φ_v = arcsin(α_v) ∈ [0, π/2]
    //   φ ≈ 0   → 수직면 (벽)
    //   φ ≈ π/2 → 수평면
    // 벽 pillar: φ_mean 작고 φ_std 작음 (일관된 수직)
    // 동적/혼합: φ_mean 변동 또는 φ_std 큼
    // use_phi_weight: 1이면 f(N)=1-exp(-3N/n_ref)로 phi mean/std 가중
    int    use_phi_weight       = 0;
    double phi_mean_thresh       = 0.35;  // [rad] ≈ 20° : 이 이하 → 수직 우세
    double phi_std_thresh        = 0.26;  // [rad] ≈ 15° : 이 이하 → 일관됨

    // ---- Unknown-space proxy 필터 --------------------
    // Case 2A에서 벽처럼 보이는 pillar에 대해 주변 pillar의
    // target k_min 이상 구간 sparse 비율을 계산하여 차량/물체 측면을 제거한다.
    int    use_unknown_space_filter = 0;
    int    unknown_radius           = 3;    // 주변 탐색 반경 (pillar grid 단위)
    double unknown_ratio_thresh     = 0.2;  // rho_unknown 이상이면 물체 후보
    double unknown_sparse_fill_thresh = 0.3; // 이하 local fill이면 빈 공간 후보

    // --- Voxel / Pillar 구성 ---
    float  voxel_size      = 0.1f;  // [m]
    int    n_voxel_min     = 4;      // voxel 내 최소 포인트 수
    int    n_pillar_min    = 10;     // pillar 내 최소 포인트 수

    // --- Idea 1: Sphericity ---
    double s_thresh        = 0.05;   // 이 이상 → DYNAMIC

    // --- Idea 2: Normal 일관성 ---
    // use_weight: 0 = f(N) 없이 단순 평균
    //             1 = f(N) = 1-exp(-3N/N_ref) 가중 평균/분산
    int    use_weight      = 0;
    double n_ref           = 20.0;   // f(N_ref) ≈ 0.95가 되는 포인트 수

    // PLANAR 조건: mu <= mu_thresh AND sigma <= sigma_thresh
    // STRONG_CORNER 조건: mu <= mu_thresh AND sigma > sigma_thresh
    // CORNER 조건: mu > mu_thresh
    double mu_thresh       = 0.35;   // [rad] ≈ 20° : 이 이하 → PLANAR
    double sigma_thresh    = 0.18;   // [rad] ≈ 20° : 이 이상 → DYNAMIC

    // --- Per-voxel corner 탐지 (PLANAR pillar 내부) ---
    // 벽-바닥 / 벽-천장 사이 부분 edge 판별을 위함
    // PLANAR로 분류된 pillar 내 각 voxel의 각도차이가
    // median * corner_multiplier 이상이면 해당 voxel을 CORNER로 분류
    // 0 = 사용 안함, 1 = 사용
    int    use_voxel_corner  = 1;
    double corner_multiplier = 5.0;  // median 대비 배수

    // --- Corner 다운샘플링 (Centroid) ---
    // CORNER로 분류된 voxel의 포인트를 voxel centroid 1점으로 대표
    //   ĉ_v = (1/N_v) Σ p_i
    // ImMesh에서 edge mesh를 일관되게 생성하기 위한 전처리
    // 0 = 사용 안 함 (모든 corner 포인트 출력)
    // 1 = 사용 (voxel당 centroid 1점 출력)
    int    use_corner_downsample = 0;

    // --- Planar(surface) feature voxel-filter 다운샘플 ---
    // offline static feature map의 planar 점을 voxel당 centroid 1점으로 축약
    // (online과 동일 방식, scan/map matching KD-Tree 입력용).
    // 전체 map은 bbox가 커서 일반 VoxelGrid는 작은 leaf에서 정수 인덱스
    // 오버플로가 나므로 ApproximateVoxelGrid(해시)로 적용한다.
    // 0 = 사용 안 함, 1 = 사용
    int    use_planar_downsample = 1;
    float  planar_leaf           = 0.1f;  // [m] surface 다운샘플 복셀 크기

    // --- [신규] Geometric primitive map (per-class voxel filter) ---
    // 분류된 voxel의 캐시 PCA(normal=u3, direction=u1, λ)를 재사용해 voxel마다
    // geometric primitive(centroid + normal/direction + residual)를 만든다.
    // 기하는 분류 voxel(voxel_size) 스케일에서 산정(재PCA 없음), 위치(centroid)만
    // 클래스별 v_store 해상도로 리샘플한다.
    int    enable_primitive_map  = 1;
    float  v_store_surface       = 0.2f;  // [m] surface primitive voxel filter
    float  v_store_edge          = 0.05f; // [m] corner  primitive voxel filter
    int    min_points_per_cell   = 1;     // primitive cell 최소 점 수 게이트

    // --- [신규] Corner 오탐 정정 (2D 수평 self-gate) ---
    // CORNER로 분류된 pillar 중 '단일 벽(수평 분포가 직선)'을 PLANAR로 되돌린다.
    // 천장·바닥(최상단·최하단 voxel) 제외 후 중간 voxel의 (x,y) 2×2 PCA로
    // e2d = λ_minor/λ_major 계산: 직선→0, ㄴ자(corner)·원반(pole)→~1.
    // e2d < corner_self_thresh 이면 단일 벽 → PLANAR로 강등. (메인 PCA·이웃 미사용)
    int    enable_corner_refine  = 1;     // 0 = 사용 안 함, 1 = 사용
    double corner_self_thresh    = 0.15;  // e2d 임계 (이 미만이면 단일 벽 → PLANAR)
};
