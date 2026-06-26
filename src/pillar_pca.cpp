#include "pillar_pca.hpp"
#include <Eigen/Dense>
#include <cmath>
#include <algorithm>
#include <numeric>
#include <limits>
#include <unordered_set>

// ─────────────────────────────────────────────────────────────────────────
//  공통 헬퍼
// ─────────────────────────────────────────────────────────────────────────
static bool eigenDecompose(const std::vector<Eigen::Vector3f> &pts,
                            double &l1, double &l2, double &l3,
                            Eigen::Vector3d &evec_min,
                            Eigen::Vector3d &evec_max)
{
    const int N = static_cast<int>(pts.size());
    if (N < 3) return false;

    Eigen::Vector3d mean = Eigen::Vector3d::Zero();
    for (const auto &p : pts) mean += p.cast<double>();
    mean /= static_cast<double>(N);

    Eigen::Matrix3d cov = Eigen::Matrix3d::Zero();
    for (const auto &p : pts)
    { Eigen::Vector3d d = p.cast<double>()-mean; cov += d*d.transpose(); }
    cov /= static_cast<double>(N);

    Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> solver(cov);
    if (solver.info() != Eigen::Success) return false;

    l1 = solver.eigenvalues()(2);
    l2 = solver.eigenvalues()(1);
    l3 = solver.eigenvalues()(0);
    // SelfAdjointEigenSolver는 고유값을 오름차순으로 정렬한다.
    //   col(0) = λ_min eigenvector (surface normal, u3)
    //   col(2) = λ_max eigenvector (edge direction, u1) — 같은 분해에서 그대로 추출
    evec_min = solver.eigenvectors().col(0).normalized();
    evec_max = solver.eigenvectors().col(2).normalized();
    return true;
}

static bool ensureVoxelPCA(const VoxelPoints &voxel)
{
    if (voxel.pca_computed)
        return voxel.pca_valid;

    voxel.pca_computed = true;
    voxel.pca_valid = eigenDecompose(voxel.points,
                                     voxel.lambda1,
                                     voxel.lambda2,
                                     voxel.lambda3,
                                     voxel.normal,
                                     voxel.direction);
    return voxel.pca_valid;
}

static double voxelCountWeight(const VoxelPoints &voxel, double n_ref)
{
    if (n_ref <= 1e-9) return 1.0;
    const double Nv = static_cast<double>(voxel.points.size());
    return 1.0 - std::exp(-3.0 * Nv / n_ref);
}

static bool eigenDecomposePillar(const PillarData &pillar,
                                 double &l1, double &l2, double &l3,
                                 Eigen::Vector3d &evec_min)
{
    const int N = static_cast<int>(pillar.point_count);
    if (N < 3) return false;

    Eigen::Vector3d mean = Eigen::Vector3d::Zero();
    for (const auto *vox : pillar.voxels)
    {
        if (!vox) continue;
        for (const auto &p : vox->points)
            mean += p.cast<double>();
    }
    mean /= static_cast<double>(N);

    Eigen::Matrix3d cov = Eigen::Matrix3d::Zero();
    for (const auto *vox : pillar.voxels)
    {
        if (!vox) continue;
        for (const auto &p : vox->points)
        {
            Eigen::Vector3d d = p.cast<double>() - mean;
            cov += d * d.transpose();
        }
    }
    cov /= static_cast<double>(N);

    Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> solver(cov);
    if (solver.info() != Eigen::Success) return false;

    l1 = solver.eigenvalues()(2);
    l2 = solver.eigenvalues()(1);
    l3 = solver.eigenvalues()(0);
    evec_min = solver.eigenvectors().col(0).normalized();
    return true;
}

// ─────────────────────────────────────────────────────────────────────────
//  Voxel 단위 PCA
// ─────────────────────────────────────────────────────────────────────────
PCAResult computeVoxelPCA(const VoxelPoints &voxel)
{
    PCAResult result;
    if (!ensureVoxelPCA(voxel)) return result;
    result.lambda1 = voxel.lambda1;
    result.lambda2 = voxel.lambda2;
    result.lambda3 = voxel.lambda3;
    if (result.lambda1 < 1e-10) return result;
    result.S = result.lambda3 / result.lambda1;
    result.L = (result.lambda1 - result.lambda2) / result.lambda1;
    result.P = (result.lambda2 - result.lambda3) / result.lambda1;
    result.n_min = voxel.normal; // surface normal 저장
    result.valid = true;
    return result;
}

// ─────────────────────────────────────────────────────────────────────────
//  Pillar 전체 PCA
// ─────────────────────────────────────────────────────────────────────────
PCAResult computePillarPCA(const PillarData &pillar)
{
    PCAResult result;
    Eigen::Vector3d evec_min;
    if (!eigenDecomposePillar(pillar,
                              result.lambda1, result.lambda2, result.lambda3,
                              evec_min)) return result;
    if (result.lambda1 < 1e-10) return result;
    result.S = result.lambda3 / result.lambda1;
    result.L = (result.lambda1 - result.lambda2) / result.lambda1;
    result.P = (result.lambda2 - result.lambda3) / result.lambda1;
    result.valid = true;
    return result;
}

// ─────────────────────────────────────────────────────────────────────────
//  Normal 일관성
// ─────────────────────────────────────────────────────────────────────────
NormalConsistency computeNormalConsistency(const PillarData &pillar,
                                            int use_weight, double n_ref)
{
    NormalConsistency nc;
    const int num_voxels = static_cast<int>(pillar.voxels.size());

    struct VN { Eigen::Vector3d n; double w; int vox_idx; };
    std::vector<VN> vnormals;
    vnormals.reserve(num_voxels);

    for (int vi = 0; vi < num_voxels; ++vi)
    {
        const auto *vox = pillar.voxels[vi];
        if (!vox || !ensureVoxelPCA(*vox)) continue;
        double w = 1.0;
        if (use_weight==1)
        {
            w = voxelCountWeight(*vox, n_ref);
        }
        vnormals.push_back({vox->normal, w, vi});
    }

    if (vnormals.size() < 2) return nc;

    const Eigen::Vector3d &n0 = vnormals[0].n;
    for (auto &vn : vnormals)
        if (vn.n.dot(n0) < 0.0) vn.n = -vn.n;

    Eigen::Vector3d n_bar = Eigen::Vector3d::Zero();
    for (const auto &vn : vnormals) n_bar += vn.w * vn.n;
    if (n_bar.norm() < 1e-10) return nc;
    n_bar.normalize();

    // theta_v/theta_valid: 모든 voxel에 대해 크기 고정
    // → nc.theta_v.size() == pillar.voxels.size() 항상 보장
    // PCA 실패 voxel은 theta_valid=0으로 표시해 median 계산에서 제외한다.
    std::vector<double> thetas(num_voxels, 0.0);
    std::vector<uint8_t> theta_valid(num_voxels, 0);
    double sum_w = 0.0;
    double sum_theta = 0.0;

    for (const auto &vn : vnormals)
    {
        double c = std::fabs(vn.n.dot(n_bar));
        c = std::min(1.0, std::max(0.0, c));
        double theta = std::acos(c);
        thetas[vn.vox_idx] = theta;
        theta_valid[vn.vox_idx] = 1;
        sum_w += vn.w;
        sum_theta += vn.w * theta;
    }

    if (sum_w <= 1e-12) return nc;
    nc.mu_theta = sum_theta / sum_w;
    double var=0;
    for (const auto &vn : vnormals)
    {
        const double d = thetas[vn.vox_idx] - nc.mu_theta;
        var += vn.w * d*d;
    }
    nc.sigma_theta = std::sqrt(var / sum_w);
    nc.theta_v = thetas;  // 전체 voxel 크기로 저장
    nc.theta_valid = theta_valid;
    nc.valid = true;
    return nc;
}

// ─────────────────────────────────────────────────────────────────────────
//  분류
// ─────────────────────────────────────────────────────────────────────────
Label classifyPillar(const PCAResult &pca, const NormalConsistency &nc,
                     const ClassifyParams &params)
{
    if (!pca.valid) return Label::SKIP;
    if (pca.S >= params.s_thresh) return Label::DYNAMIC;
    if (!nc.valid) return Label::DYNAMIC;
    if (nc.mu_theta <= params.mu_thresh &&
        nc.sigma_theta <= params.sigma_thresh)
        return Label::PLANAR;
    return Label::CORNER;
}

// ─────────────────────────────────────────────────────────────────────────
//  Voxel Centroid
//
//  voxel 내 모든 포인트의 산술 평균 좌표를 계산한다.
//  반환값은 합성 좌표 (원본 포인트 아님).
// ─────────────────────────────────────────────────────────────────────────
static Eigen::Vector3f voxelCentroid(const std::vector<Eigen::Vector3f> &pts)
{
    Eigen::Vector3f c = Eigen::Vector3f::Zero();
    for (const auto &p : pts) c += p;
    return c / static_cast<float>(pts.size());
}

// ─────────────────────────────────────────────────────────────────────────
//  Geometric primitive map (per-class voxel filter)
//
//  분류 완료된 색상 클라우드에서 살아남은 voxel을 클래스별로 모아 voxel마다
//  primitive 1개를 만든다. 기하(방향·residual)는 분류 voxel 스케일의 캐시 PCA를
//  그대로 재사용하고(재PCA 없음), 위치(centroid)만 클래스별 v_store 해상도로
//  리샘플한다.
//   - v_store == voxel_size : voxel ↔ primitive 1:1
//   - v_store <  voxel_size : voxel 내부를 v_store bin으로 세분 (위치 dense,
//                             방향·residual은 부모 voxel 공유)
//   - v_store >  voxel_size : 여러 voxel을 v_store cell로 묶음 (방향·residual은
//                             점 수 가중 평균, 부호 정렬)
// ─────────────────────────────────────────────────────────────────────────
void buildPrimitiveMaps(
    const pcl::PointCloud<pcl::PointXYZRGB>::Ptr &classified,
    const std::unordered_map<VoxelKey, VoxelPoints, VoxelKeyHash> &voxel_map,
    const ClassifyParams &params,
    pcl::PointCloud<pcl::PointXYZRGBNormal>::Ptr &surface_primitives,
    pcl::PointCloud<pcl::PointXYZRGBNormal>::Ptr &corner_primitives,
    int &out_surface_count,
    int &out_corner_count,
    int &out_rejected_count)
{
    surface_primitives.reset(new pcl::PointCloud<pcl::PointXYZRGBNormal>());
    corner_primitives.reset(new pcl::PointCloud<pcl::PointXYZRGBNormal>());
    out_surface_count  = 0;
    out_corner_count   = 0;
    out_rejected_count = 0;
    if (!classified || classified->empty() || params.voxel_size <= 0.0f)
        return;

    const float inv_classify = 1.0f / params.voxel_size;

    // 1) 최종 색상 클라우드에서 살아남은 voxel의 클래스 복원.
    //    색상이 곧 클래스 태그 (흰색=surface, 그 외=corner) — splitFeatureClasses와 동일.
    std::unordered_map<VoxelKey, bool, VoxelKeyHash> surviving; // true = surface
    surviving.reserve(classified->size());
    for (const auto &pt : classified->points)
    {
        VoxelKey key;
        key.i = static_cast<int64_t>(std::floor(pt.x * inv_classify));
        key.j = static_cast<int64_t>(std::floor(pt.y * inv_classify));
        key.k = static_cast<int64_t>(std::floor(pt.z * inv_classify));
        const bool is_surface = (pt.r > 200 && pt.g > 200 && pt.b > 200);
        surviving[key] = is_surface; // voxel 1개 = 단일 클래스
    }

    struct CellAccum
    {
        Eigen::Vector3d sum_pos = Eigen::Vector3d::Zero();
        Eigen::Vector3d sum_dir = Eigen::Vector3d::Zero(); // 부호 정렬 후 누적
        Eigen::Vector3d ref_dir = Eigen::Vector3d::Zero(); // 부호 정렬 기준
        double   sum_res = 0.0;
        uint32_t n       = 0;
    };

    auto buildClass = [&](bool want_surface, float v_store,
                          uint8_t cr, uint8_t cg, uint8_t cb,
                          pcl::PointCloud<pcl::PointXYZRGBNormal>::Ptr &out,
                          int &out_count)
    {
        if (v_store <= 0.0f) return;
        const float inv_store = 1.0f / v_store;
        std::unordered_map<VoxelKey, CellAccum, VoxelKeyHash> cells;

        for (const auto &sv : surviving)
        {
            if (sv.second != want_surface) continue;
            auto it = voxel_map.find(sv.first);
            if (it == voxel_map.end()) continue;
            const VoxelPoints &vox = it->second;
            if (!ensureVoxelPCA(vox)) continue;

            // 부모 voxel 기하 (분류 스케일, 재PCA 없음)
            Eigen::Vector3d dir = want_surface ? vox.normal : vox.direction;
            if (dir.norm() < 1e-9) continue;
            dir.normalize();
            const double lsum = vox.lambda1 + vox.lambda2 + vox.lambda3;
            double residual = 0.0;
            if (lsum > 1e-12)
                residual = want_surface ? (vox.lambda3 / lsum)
                                        : ((vox.lambda2 + vox.lambda3) / lsum);

            // 위치만 v_store 해상도로 리샘플
            for (const auto &p : vox.points)
            {
                VoxelKey ck;
                ck.i = static_cast<int64_t>(std::floor(p.x() * inv_store));
                ck.j = static_cast<int64_t>(std::floor(p.y() * inv_store));
                ck.k = static_cast<int64_t>(std::floor(p.z() * inv_store));
                CellAccum &c = cells[ck];
                c.sum_pos += p.cast<double>();
                Eigen::Vector3d d = dir;
                if (c.n == 0)                    c.ref_dir = d;
                else if (d.dot(c.ref_dir) < 0.0) d = -d;
                c.sum_dir += d;
                c.sum_res += residual;
                c.n       += 1;
            }
        }

        out->reserve(cells.size());
        for (const auto &ckv : cells)
        {
            const CellAccum &c = ckv.second;
            if (static_cast<int>(c.n) < params.min_points_per_cell)
            { out_rejected_count += 1; continue; }

            Eigen::Vector3d dir = c.sum_dir;
            if (dir.norm() < 1e-9) { out_rejected_count += 1; continue; }
            dir.normalize();
            const Eigen::Vector3d centroid = c.sum_pos / static_cast<double>(c.n);

            pcl::PointXYZRGBNormal q;
            q.x = static_cast<float>(centroid.x());
            q.y = static_cast<float>(centroid.y());
            q.z = static_cast<float>(centroid.z());
            q.r = cr; q.g = cg; q.b = cb;
            q.normal_x  = static_cast<float>(dir.x());
            q.normal_y  = static_cast<float>(dir.y());
            q.normal_z  = static_cast<float>(dir.z());
            q.curvature = static_cast<float>(c.sum_res / static_cast<double>(c.n));
            out->push_back(q);
            out_count += 1;
        }
        out->width    = static_cast<uint32_t>(out->size());
        out->height   = 1;
        out->is_dense = true;
    };

    buildClass(true,  params.v_store_surface, 255, 255, 255,
               surface_primitives, out_surface_count);
    buildClass(false, params.v_store_edge,      0,   0, 255,
               corner_primitives,  out_corner_count);
}


// ─────────────────────────────────────────────────────────────────────────
//  Corner 오탐 정정용 2D 수평 PCA (self-gate, Option B)
//
//  CORNER 후보 pillar의 천장·바닥(최상단 k_max·최하단 k_min voxel)을 제외한
//  "중간" voxel 포인트들의 (x,y) 2×2 공분산을 구해 두 고윳값 비
//  e2d = λ_minor / λ_major (λ_major ≥ λ_minor ≥ 0) 를 반환한다.
//    - 직선(단일 벽)          : 수평이 1D → e2d ≈ 0
//    - ㄴ자(corner)·원반(pole) : 수평이 2D → e2d ≈ 1
//  중간 voxel 포인트가 2개 미만이면 -1(판정 불가)을 반환한다.
//  (z·메인 dynamic-게이트 PCA는 건드리지 않는 독립 계산.)
// ─────────────────────────────────────────────────────────────────────────
static double middleHorizontalRatio(const PillarData &pillar)
{
    int64_t k_min = std::numeric_limits<int64_t>::max();
    int64_t k_max = std::numeric_limits<int64_t>::lowest();
    for (const auto *vox : pillar.voxels)
    {
        if (!vox) continue;
        if (vox->k_index < k_min) k_min = vox->k_index;
        if (vox->k_index > k_max) k_max = vox->k_index;
    }
    if (k_max <= k_min) return -1.0;  // 중간 층 없음 (단층/2층)

    // 1) 중간 voxel(천장·바닥 제외) (x,y) 평균
    double sx = 0.0, sy = 0.0;
    uint64_t n = 0;
    for (const auto *vox : pillar.voxels)
    {
        if (!vox || vox->k_index == k_min || vox->k_index == k_max) continue;
        for (const auto &p : vox->points)
        { sx += static_cast<double>(p.x()); sy += static_cast<double>(p.y()); ++n; }
    }
    if (n < 2) return -1.0;
    const double mx = sx / static_cast<double>(n);
    const double my = sy / static_cast<double>(n);

    // 2) (x,y) 2×2 공분산
    double cxx = 0.0, cxy = 0.0, cyy = 0.0;
    for (const auto *vox : pillar.voxels)
    {
        if (!vox || vox->k_index == k_min || vox->k_index == k_max) continue;
        for (const auto &p : vox->points)
        {
            const double dx = static_cast<double>(p.x()) - mx;
            const double dy = static_cast<double>(p.y()) - my;
            cxx += dx * dx; cxy += dx * dy; cyy += dy * dy;
        }
    }
    const double inv = 1.0 / static_cast<double>(n);
    cxx *= inv; cxy *= inv; cyy *= inv;

    // 3) 2×2 대칭행렬 고윳값 (closed-form)
    const double tr  = cxx + cyy;
    const double det = cxx * cyy - cxy * cxy;
    double disc = tr * tr * 0.25 - det;
    if (disc < 0.0) disc = 0.0;
    const double s = std::sqrt(disc);
    const double l_major = 0.5 * tr + s;
    const double l_minor = 0.5 * tr - s;
    if (l_major < 1e-12) return -1.0;
    double e2d = l_minor / l_major;
    if (e2d < 0.0) e2d = 0.0;
    return e2d;
}

// ─────────────────────────────────────────────────────────────────────────
//  전체 pillar 분류
//
//  필터링 순서:
//  [1] voxel PCA filter  : S >= voxel_s_thresh 인 voxel 제거
//  [2] k_span filter     : k_span < H_min_voxel → pillar 전체 제거
//  [3] fill_ratio filter : occupied_ratio <= fill_ratio_thresh 이면
//                          k_min/k_max 근방만 유지, 사이 제거
//  [4] normal 일관성     : PLANAR vs CORNER 분류
// ─────────────────────────────────────────────────────────────────────────
pcl::PointCloud<pcl::PointXYZRGB>::Ptr classifyAllPillars(
    const std::unordered_map<PillarKey, PillarData, PillarKeyHash> &pillar_map,
    const ClassifyParams &params,
    float floor_z_ref,
    int &out_planar_count,
    int &out_corner_count,
    int &out_voxel_dynamic_count,
    int &out_pillar_min_count,
    int &out_pillar_dynamic_count,
    int &out_span_dynamic_count,
    int &out_fill_dynamic_count,
    int &out_voxel_corner_count,
    int &out_wall_pillar_count,
    int &out_corner_ds_removed,
    int &out_corner_refined_count)
{
    pcl::PointCloud<pcl::PointXYZRGB>::Ptr output(
        new pcl::PointCloud<pcl::PointXYZRGB>());
    const bool needs_unknown_filter =
        params.use_unknown_space_filter && params.unknown_radius > 0;
    const bool needs_height_filter = params.use_floor_height_filter;
    const bool needs_post_filter = needs_unknown_filter || needs_height_filter;

    // output points 재할당 최소화를 위한 reserve
    //   대략 입력 포인트 수 정도를 최대로 가정 (동적 객체 제거로 실제로는 더 적음)
    size_t total_input_points = 0;
    for (const auto &kv : pillar_map)
        total_input_points += kv.second.point_count;
    output->points.reserve(total_input_points);

    out_planar_count        = 0;
    out_corner_count        = 0;
    out_voxel_dynamic_count = 0;
    out_pillar_min_count    = 0;
    out_pillar_dynamic_count= 0;
    out_span_dynamic_count  = 0;
    out_fill_dynamic_count  = 0;
    out_voxel_corner_count  = 0;
    out_wall_pillar_count   = 0;
    out_corner_ds_removed   = 0;
    out_corner_refined_count= 0;

    enum class EmitKind : uint8_t { PLANAR, CORNER, VOXEL_CORNER };
    struct EmittedPoint
    {
        PillarKey key;
        int64_t voxel_k;
        pcl::PointXYZRGB point;
        EmitKind kind;
        int ds_removed;
    };

    std::vector<EmittedPoint> emitted_points;
    if (needs_post_filter)
        emitted_points.reserve(total_input_points);
    std::unordered_map<PillarKey, PillarData, PillarKeyHash> survived_map;
    if (needs_post_filter)
        survived_map.reserve(pillar_map.size());
    std::vector<PillarKey> unknown_candidate_keys;
    std::unordered_map<PillarKey, std::unordered_set<int64_t>, PillarKeyHash>
        height_filter_voxel_keys;

    auto addEmittedPoint = [&](const PillarKey &key,
                               int64_t voxel_k,
                               const Eigen::Vector3f &pt,
                               uint8_t r, uint8_t g, uint8_t b,
                               EmitKind kind,
                               int ds_removed = 0) {
        pcl::PointXYZRGB p;
        p.x = pt.x(); p.y = pt.y(); p.z = pt.z();
        p.r = r; p.g = g; p.b = b;
        if (needs_post_filter)
        {
            emitted_points.push_back({key, voxel_k, p, kind, ds_removed});
            return;
        }

        output->push_back(p);
        if (kind == EmitKind::PLANAR)
        {
            out_planar_count += 1;
        }
        else if (kind == EmitKind::CORNER)
        {
            out_corner_count += 1;
            out_corner_ds_removed += ds_removed;
        }
        else
        {
            out_corner_count += 1;
            out_voxel_corner_count += 1;
            out_corner_ds_removed += ds_removed;
        }
    };

    auto storeSurvivedVoxel = [&](const PillarKey &key, const VoxelPoints *vox) {
        if (!needs_post_filter || !vox) return;
        PillarData pd;
        pd.point_count = vox->points.size();
        pd.voxels.push_back(vox);
        survived_map[key] = std::move(pd);
    };

    auto storeSurvivedPillar = [&](const PillarKey &key, const PillarData &pillar) {
        if (!needs_post_filter) return;
        survived_map[key] = pillar;
    };

    auto meanZOfVoxel = [](const VoxelPoints *vox) -> double {
        if (!vox || vox->points.empty()) return 0.0;
        double sum_z = 0.0;
        for (const auto &pt : vox->points)
            sum_z += static_cast<double>(pt.z());
        return sum_z / static_cast<double>(vox->points.size());
    };

    // ── 공통 헬퍼: voxel 포인트를 PLANAR(흰색) 출력 후보로 저장 ───────────
    auto emitPlanarVoxel = [&](const PillarKey &key,
                               const VoxelPoints *vox,
                               bool use_height_filter = false) {
        if (!vox) return;
        storeSurvivedVoxel(key, vox);
        if (needs_height_filter && use_height_filter)
            height_filter_voxel_keys[key].insert(vox->k_index);
        for (const auto &pt : vox->points)
            addEmittedPoint(key, vox->k_index, pt, 255, 255, 255,
                            EmitKind::PLANAR);
    };
 
    // ── 공통 헬퍼: voxel normal과 z축 내적 (α) ──────────────────────────────
    const Eigen::Vector3d z_axis(0.0, 0.0, 1.0);
    auto alphaOfVoxel = [&z_axis](const VoxelPoints *vox) -> double {
        if (!vox) return 0.0;
        if (!ensureVoxelPCA(*vox))
            return 0.0;
        return std::fabs(vox->normal.dot(z_axis));
    };

    auto kMinOfPillar = [](const PillarData &pillar) -> int64_t {
        int64_t k_min = std::numeric_limits<int64_t>::max();
        for (const auto *vox : pillar.voxels)
            if (vox) k_min = std::min(k_min, vox->k_index);
        return k_min;
    };

    auto bottomVoxelOfPillar = [](const PillarData &pillar)
        -> const VoxelPoints * {
        const VoxelPoints *bottom = nullptr;
        int64_t k_min = std::numeric_limits<int64_t>::max();
        for (const auto *vox : pillar.voxels)
        {
            if (!vox) continue;
            if (vox->k_index < k_min)
            {
                k_min = vox->k_index;
                bottom = vox;
            }
        }
        return bottom;
    };

    auto localBottomMedianZ = [&](const auto &source_map,
                                  const PillarKey &key,
                                  double &median_z) -> bool {
        std::vector<double> bottom_zs;
        const int r = params.floor_height_radius;
        const int r2 = r * r;

        for (int di = -r; di <= r; ++di)
        {
            for (int dj = -r; dj <= r; ++dj)
            {
                if (di == 0 && dj == 0) continue;
                if (di * di + dj * dj > r2) continue;

                PillarKey nb{key.i + di, key.j + dj};
                auto nb_it = source_map.find(nb);
                if (nb_it == source_map.end() ||
                    nb_it->second.voxels.empty())
                    continue;

                const VoxelPoints *bottom =
                    bottomVoxelOfPillar(nb_it->second);
                if (!bottom) continue;
                bottom_zs.push_back(meanZOfVoxel(bottom));
            }
        }

        if (bottom_zs.empty()) return false;
        std::sort(bottom_zs.begin(), bottom_zs.end());
        const size_t mid = bottom_zs.size() / 2;
        if (bottom_zs.size() % 2 == 0)
            median_z = 0.5 * (bottom_zs[mid - 1] + bottom_zs[mid]);
        else
            median_z = bottom_zs[mid];
        return true;
    };

    for (const auto &kv : pillar_map)
    {
        const PillarData &pillar_orig = kv.second;
 
        // ── [1] Voxel PCA filter ─────────────────────────────────────────
        PillarData pillar_after_voxel;
        const PillarData *ptr = &pillar_orig;
 
        if (params.use_voxel_filter)
        {
            pillar_after_voxel.voxels.reserve(pillar_orig.voxels.size());
 
            for (const auto *vox : pillar_orig.voxels)
            {
                if (!vox || static_cast<int>(vox->points.size()) < params.n_voxel_min)
                    continue;
                PCAResult vr = computeVoxelPCA(*vox);
                if (vr.valid && vr.S >= params.voxel_s_thresh)
                { out_voxel_dynamic_count += static_cast<int>(vox->points.size()); continue; }
                pillar_after_voxel.point_count += vox->points.size();
                pillar_after_voxel.voxels.push_back(vox);
            }
            ptr = &pillar_after_voxel;
        }
 
        // ── [2-3] Per-pillar 통합 필터 ───────────────────────────────────
        PillarData pillar_after_gap;
        PillarData pillar_after_span;
        bool is_wall_pillar = true;
 
        if (params.use_span_filter && !ptr->voxels.empty())
        {
            double local_floor_z = static_cast<double>(floor_z_ref);
            localBottomMedianZ(pillar_map, kv.first, local_floor_z);

            // 큰 vertical gap이 있으면 사람/나뭇잎처럼 서로 떨어진 component로 본다.
            // 아래 component가 바닥 근처의 낮은 물체면 아래쪽만 제거하고,
            // 위쪽 component는 기존 span/fill/φ 분류로 계속 처리한다.
            if (params.use_low_object_filter &&
                params.gap_min_voxel > 0 &&
                ptr->voxels.size() > 2)
            {
                std::vector<const VoxelPoints *> sorted_voxels;
                sorted_voxels.reserve(ptr->voxels.size());
                for (const auto *vox : ptr->voxels)
                    if (vox) sorted_voxels.push_back(vox);

                std::sort(sorted_voxels.begin(), sorted_voxels.end(),
                          [](const VoxelPoints *a, const VoxelPoints *b) {
                              return a->k_index < b->k_index;
                          });

                int split_idx = -1;
                int64_t best_gap = -1;
                for (size_t vi = 1; vi < sorted_voxels.size(); ++vi)
                {
                    const int64_t empty_gap =
                        sorted_voxels[vi]->k_index -
                        sorted_voxels[vi - 1]->k_index - 1;
                    if (empty_gap >= params.gap_min_voxel &&
                        empty_gap > best_gap)
                    {
                        best_gap = empty_gap;
                        split_idx = static_cast<int>(vi);
                    }
                }

                if (split_idx > 0 &&
                    split_idx < static_cast<int>(sorted_voxels.size()))
                {
                    const VoxelPoints *lower_bot = sorted_voxels.front();
                    const VoxelPoints *lower_top =
                        sorted_voxels[static_cast<size_t>(split_idx - 1)];
                    const int64_t lower_span =
                        lower_top->k_index - lower_bot->k_index;
                    const bool lower_near_floor =
                        meanZOfVoxel(lower_bot) <=
                        local_floor_z + params.height_min;
                    const bool lower_too_low =
                        lower_span < static_cast<int64_t>(params.H_min_voxel);

                    if (lower_near_floor && lower_too_low)
                    {
                        const bool keep_lower_floor =
                            alphaOfVoxel(lower_bot) >= params.horiz_normal_thresh;
                        for (int vi = 0; vi < split_idx; ++vi)
                        {
                            if (keep_lower_floor &&
                                sorted_voxels[static_cast<size_t>(vi)] == lower_bot)
                                continue;
                            out_fill_dynamic_count +=
                                static_cast<int>(sorted_voxels[vi]->points.size());
                        }

                        if (keep_lower_floor)
                            emitPlanarVoxel(kv.first, lower_bot, true);

                        for (size_t vi = static_cast<size_t>(split_idx);
                             vi < sorted_voxels.size(); ++vi)
                        {
                            const auto *vox = sorted_voxels[vi];
                            pillar_after_gap.point_count += vox->points.size();
                            pillar_after_gap.voxels.push_back(vox);
                        }

                        if (pillar_after_gap.voxels.empty())
                            continue;
                        ptr = &pillar_after_gap;
                    }
                }
            }

            // k_min/k_max + bot/top 포인터 (1회 순회)
            int64_t k_min = std::numeric_limits<int64_t>::max();
            int64_t k_max = std::numeric_limits<int64_t>::lowest();
            const VoxelPoints *vox_bot = nullptr;
            const VoxelPoints *vox_top = nullptr;
            for (const auto *vox : ptr->voxels)
            {
                if (!vox) continue;
                if (vox->k_index < k_min) { k_min = vox->k_index; vox_bot = vox; }
                if (vox->k_index > k_max) { k_max = vox->k_index; vox_top = vox; }
            }
            const int64_t k_span = k_max - k_min;
            const int occupied = static_cast<int>(ptr->voxels.size());
            const double fill_ratio = (k_span > 0)
                ? static_cast<double>(occupied) / static_cast<double>(k_span)
                : 1.0;
            const bool span_too_low =
                k_span < static_cast<int64_t>(params.H_min_voxel);
            const bool bottom_near_floor =
                vox_bot && meanZOfVoxel(vox_bot) <=
                    local_floor_z + params.height_min;

            // gap이 없더라도 바닥 근처에서 시작한 낮은 component는 동적 객체
            // 후보로 본다. 단, 최하단 voxel이 수평이면 바닥으로 보존한다.
            if (ptr->voxels.size() != 1 &&
                params.use_low_object_filter &&
                span_too_low &&
                bottom_near_floor)
            {
                const bool keep_bottom_floor =
                    alphaOfVoxel(vox_bot) >= params.horiz_normal_thresh;
                for (const auto *vox : ptr->voxels)
                {
                    if (!vox) continue;
                    if (keep_bottom_floor && vox == vox_bot) continue;
                    out_span_dynamic_count += static_cast<int>(vox->points.size());
                }
                if (keep_bottom_floor)
                    emitPlanarVoxel(kv.first, vox_bot, true);
                continue;
            }

            // // 기본 H_min_voxel 제거도 low-object 필터가 켜졌을 때만 수행한다.
            // // 단, 최하단 voxel이 수평이면 실제 바닥으로 보고 그 voxel만 보존한다.
            // if (ptr->voxels.size() != 1 &&
            //     params.use_low_object_filter &&
            //     span_too_low)
            // {
            //     const bool keep_bottom_floor =
            //         alphaOfVoxel(vox_bot) >= params.horiz_normal_thresh;
            //     for (const auto *vox : ptr->voxels)
            //     {
            //         if (!vox) continue;
            //         if (keep_bottom_floor && vox == vox_bot) continue;
            //         out_span_dynamic_count += static_cast<int>(vox->points.size());
            //     }
            //     if (keep_bottom_floor)
            //         emitPlanarVoxel(kv.first, vox_bot, true);
            //     continue;
            // }

            // per-pillar α_top (천장 유무 판정에 사용)
            const double alpha_top = alphaOfVoxel(vox_top);
            const bool top_is_horiz = (alpha_top >= params.horiz_normal_thresh);
 
            // ────────────────────────────────────────────────────────────
            // Case 1: voxel 1개 — 바닥 전용 처리
            // ────────────────────────────────────────────────────────────
            if (ptr->voxels.size() == 1)
            {
                const double alpha_bot = alphaOfVoxel(vox_bot);
                if (alpha_bot >= params.horiz_normal_thresh && vox_bot)
                    emitPlanarVoxel(kv.first, vox_bot, true);
                else
                    out_fill_dynamic_count += static_cast<int>(ptr->point_count);
                continue;
            }
 
            // ────────────────────────────────────────────────────────────
            // Case 2: voxel 2개 이상
            // ────────────────────────────────────────────────────────────
 
            // ── Case 2A: fill_ratio 높음 → φ 통계로 벽/동적 판정 ─────────
            if (fill_ratio > params.fill_ratio_thresh)
            {
                // k_min & k_max 제외한 중간 voxel로 φ mean/std 계산
                struct PhiSample { double phi; double w; };
                std::vector<PhiSample> phi_list;
                phi_list.reserve(ptr->voxels.size());
                for (const auto *vox : ptr->voxels)
                {
                    if (!vox || vox == vox_bot || vox == vox_top) continue;
                    const double a = alphaOfVoxel(vox);
                    const double a_clamped = std::min(1.0, std::max(0.0, a));
                    const double w = (params.use_phi_weight == 1)
                        ? voxelCountWeight(*vox, params.n_ref)
                        : 1.0;
                    phi_list.push_back({std::asin(a_clamped), w});
                }
 
                bool is_wall_phi = false;
                if (phi_list.size() >= 2)
                {
                    double sum_w = 0.0;
                    double sum_phi = 0.0;
                    for (const auto &sample : phi_list)
                    {
                        sum_w += sample.w;
                        sum_phi += sample.w * sample.phi;
                    }
                    const double denom = (sum_w > 1e-12)
                        ? sum_w
                        : static_cast<double>(phi_list.size());
                    const double phi_mean = sum_phi / denom;
                    double var = 0.0;
                    for (const auto &sample : phi_list)
                    {
                        const double d = sample.phi - phi_mean;
                        var += sample.w * d*d;
                    }
                    const double phi_std = std::sqrt(var / denom);
 
                    is_wall_phi = (phi_mean < params.phi_mean_thresh) &&
                                  (phi_std  < params.phi_std_thresh);
                }
 
                if (is_wall_phi)
                {
                    if (!top_is_horiz)
                    {
                        // φ 일관 + α_top 수직 → 진짜 벽 (A/E) → 전체 보존
                        // is_wall_pillar=true 유지, ptr 변경 없음 → Stage 4
                    }
                    else
                    {
                        // φ 일관 + α_top 수평 → 박스/책상 (F) → k_min만 보존
                        is_wall_pillar = false;
                        const double alpha_bot = alphaOfVoxel(vox_bot);
                        const bool bot_ok = (alpha_bot >= params.horiz_normal_thresh) && vox_bot;
                        for (const auto *vox : ptr->voxels)
                        {
                            if (!vox) continue;
                            if (vox == vox_bot && bot_ok) continue;
                            out_fill_dynamic_count += static_cast<int>(vox->points.size());
                        }
                        if (bot_ok) emitPlanarVoxel(kv.first, vox_bot, true);
                        continue;
                    }
                }
                else
                {
                    // φ 불일관 → 동적/혼합 → k_min만 보존
                    is_wall_pillar = false;
                    const double alpha_bot = alphaOfVoxel(vox_bot);
                    const bool bot_ok = (alpha_bot >= params.horiz_normal_thresh) && vox_bot;
                    for (const auto *vox : ptr->voxels)
                    {
                        if (!vox) continue;
                        if (vox == vox_bot && bot_ok) continue;
                        out_fill_dynamic_count += static_cast<int>(vox->points.size());
                    }
                    if (bot_ok) emitPlanarVoxel(kv.first, vox_bot, true);
                    continue;
                }
            }
            // ── Case 2B: fill_ratio 낮음 → per-pillar 천장 판정 ─────────
            else
            {
                is_wall_pillar = false;
 
                const double alpha_bot = alphaOfVoxel(vox_bot);
                const bool keep_bot = (alpha_bot >= params.horiz_normal_thresh) && vox_bot;
                bool keep_top = top_is_horiz && vox_top;  // per-pillar 천장 판정
                if (needs_height_filter && keep_bot)
                    height_filter_voxel_keys[kv.first].insert(vox_bot->k_index);
                if (needs_height_filter && keep_top)
                    height_filter_voxel_keys[kv.first].insert(vox_top->k_index);
 
                pillar_after_span.voxels.reserve(2);
 
                for (const auto *vox : ptr->voxels)
                {
                    if (!vox) continue;
                    const bool is_bot = (vox == vox_bot);
                    const bool is_top = (vox == vox_top);
                    const bool keep = (is_bot && keep_bot) || (is_top && keep_top);
                    if (keep)
                    {
                        pillar_after_span.point_count += vox->points.size();
                        pillar_after_span.voxels.push_back(vox);
                    }
                    else
                    {
                        out_fill_dynamic_count += static_cast<int>(vox->points.size());
                    }
                }
 
                // bot/top만 남은 경우 PLANAR 직접 출력 후 Stage 4 건너뜀
                if (pillar_after_span.voxels.size() <= 1)
                {
                    if (keep_bot) emitPlanarVoxel(kv.first, vox_bot, true);
                    if (keep_top && !keep_bot) emitPlanarVoxel(kv.first, vox_top, true);
                    continue;
                }
 
                ptr = &pillar_after_span;
            }
        }

        // ── [4] Pillar 최소 포인트 체크 ──────────────────────────────────
        if (static_cast<int>(ptr->point_count) < params.n_pillar_min)
        {
            out_pillar_min_count += static_cast<int>(ptr->point_count);
            continue;
        }

        // ── [4] PCA + Normal 일관성 + 분류 ───────────────────────────────
        PCAResult pca = computePillarPCA(*ptr);

        NormalConsistency nc;
        if (pca.valid && pca.S < params.s_thresh)
            nc = computeNormalConsistency(*ptr, params.use_weight, params.n_ref);

        Label lbl = classifyPillar(pca, nc, params);

        if (lbl == Label::DYNAMIC || lbl == Label::SKIP)
        { out_pillar_dynamic_count += static_cast<int>(ptr->point_count); continue; }

        // ── [신규] Corner 오탐 정정 (2D 수평 self-gate, Option B) ──────────
        //   CORNER 후보의 천장·바닥(k_max·k_min voxel) 제외 후 중간 voxel의
        //   (x,y) 2×2 PCA로 e2d=λ_minor/λ_major 산정. 단일 벽(직선, e2d 작음)이면
        //   normal fluctuation에 의한 오탐 → PLANAR로 정정(순수 surface, voxel-corner
        //   미탐지). 원반(pole)·ㄴ자(corner)는 e2d가 높아 그대로 CORNER 유지.
        bool refined_planar = false;
        if (params.enable_corner_refine && lbl == Label::CORNER)
        {
            const double e2d = middleHorizontalRatio(*ptr);
            if (e2d >= 0.0 && e2d < params.corner_self_thresh)
            {
                out_corner_refined_count += static_cast<int>(ptr->point_count);
                lbl = Label::PLANAR;
                refined_planar = true;
            }
        }

        storeSurvivedPillar(kv.first, *ptr);
        if (needs_unknown_filter && is_wall_pillar)
            unknown_candidate_keys.push_back(kv.first);

        // ── 색상 결정 ─────────────────────────────────────────────────────
        uint8_t r=0, g=0, b=0;
        if (lbl == Label::CORNER)
        {
            if (params.use_corner_downsample)
            {
                // Per-voxel centroid: 각 voxel의 포인트 평균 좌표 1점 출력
                //   ĉ_v = (1/N_v) Σ p_i
                for (const auto *vox : ptr->voxels)
                {
                    if (!vox) continue;
                    Eigen::Vector3f c = voxelCentroid(vox->points);
                    addEmittedPoint(kv.first, vox->k_index, c, 0, 0, 255,
                                    EmitKind::CORNER,
                                    static_cast<int>(vox->points.size()) - 1);
                }
                continue;  // 일괄 출력 건너뜀
            }
            r=0; g=0; b=255;
        }
        else // PLANAR -> voxel corner 결정
        {
            if (!refined_planar &&   // 2D self-gate로 정정된 단일 벽은 순수 surface로
                params.use_voxel_corner &&
                is_wall_pillar &&
                nc.valid &&
                nc.theta_v.size() == ptr->voxels.size() &&
                nc.theta_valid.size() == ptr->voxels.size())
            {
                out_wall_pillar_count++;  // 탐지 대상 벽 pillar 수

                std::vector<double> sorted_t;
                sorted_t.reserve(nc.theta_v.size());
                for (size_t vi = 0; vi < nc.theta_v.size(); ++vi)
                {
                    if (nc.theta_valid[vi])
                        sorted_t.push_back(nc.theta_v[vi]);
                }
                if (!sorted_t.empty())
                {
                    std::sort(sorted_t.begin(), sorted_t.end());
                    double median_theta = sorted_t[sorted_t.size()/2];
                    double thresh_theta = median_theta * params.corner_multiplier;

                    for (size_t vi = 0; vi < ptr->voxels.size(); ++vi)
                    {
                        if (nc.theta_valid[vi] && nc.theta_v[vi] > thresh_theta)
                        {
                            const auto *vox = ptr->voxels[vi];
                            if (!vox) continue;
                            if (params.use_corner_downsample)
                            {
                                Eigen::Vector3f c = voxelCentroid(vox->points);
                                addEmittedPoint(
                                    kv.first, vox->k_index, c,
                                    255, 0, 0, EmitKind::VOXEL_CORNER,
                                    static_cast<int>(vox->points.size()) - 1);
                            }
                            else
                            {
                                for (const auto &pt : vox->points)
                                    addEmittedPoint(kv.first, vox->k_index,
                                                    pt, 255, 0, 0,
                                                    EmitKind::VOXEL_CORNER);
                            }
                        }
                        else
                        {
                            const auto *vox = ptr->voxels[vi];
                            if (!vox) continue;
                            for (const auto &pt : vox->points)
                                addEmittedPoint(kv.first, vox->k_index,
                                                pt, 255, 255, 255,
                                                EmitKind::PLANAR);
                        }
                    }
                    continue;
                }
            }

            // 단순 PLANAR (voxel corner 없음) → 흰색
            r=255; g=255; b=255;
        }

        // ── 색상 일괄 적용 (CORNER pillar, 단순 PLANAR) ──────────────────
        for (const auto *vox : ptr->voxels)
        {
            if (!vox) continue;
            for (const auto &pt : vox->points)
                addEmittedPoint(kv.first, vox->k_index, pt, r, g, b,
                                lbl == Label::CORNER ? EmitKind::CORNER
                                                     : EmitKind::PLANAR);
        }
    }

    // ── [5] 2-pass Unknown-space 필터 ───────────────────────────────────
    // 최종 특징 분류까지 살아남은 wall-like pillar만 대상으로 sparse-neighbor
    // ratio를 계산한다. void cell도 분모에 포함해 외벽 주변의 sparse 비율이
    // 과하게 커지지 않도록 하고, 제거는 target pillar에만 적용한다.
    std::unordered_set<PillarKey, PillarKeyHash> unknown_remove_keys;
    if (needs_unknown_filter)
    {
        auto sparseNeighborsOf = [&](const PillarKey &key,
                                     std::vector<PillarKey> &sparse_keys) -> double {
            sparse_keys.clear();

            auto target_it = survived_map.find(key);
            if (target_it == survived_map.end() ||
                target_it->second.voxels.empty())
                return 0.0;

            const int64_t target_k_min = kMinOfPillar(target_it->second);
            if (target_k_min == std::numeric_limits<int64_t>::max())
                return 0.0;

            const int r = params.unknown_radius;
            const int r2 = r * r;
            int total_neighbors = 0;

            for (int di = -r; di <= r; ++di)
            {
                for (int dj = -r; dj <= r; ++dj)
                {
                    if (di == 0 && dj == 0) continue;
                    if (di * di + dj * dj > r2) continue;
                    total_neighbors++;

                    PillarKey nb{key.i + di, key.j + dj};
                    auto nb_it = survived_map.find(nb);
                    if (nb_it == survived_map.end() ||
                        nb_it->second.voxels.empty())
                        continue;  // void 또는 기존 필터에서 제거된 pillar

                    const PillarData &neighbor = nb_it->second;
                    int64_t neighbor_k_max = std::numeric_limits<int64_t>::lowest();
                    int occupied_in_range = 0;
                    for (const auto *vox : neighbor.voxels)
                    {
                        if (!vox) continue;
                        neighbor_k_max = std::max(neighbor_k_max, vox->k_index);
                        if (vox->k_index >= target_k_min)
                            occupied_in_range++;
                    }

                    if (neighbor_k_max < target_k_min)
                        continue;  // target 높이 구간과 겹치지 않는 낮은 floor류 제외

                    const int64_t denom_k = neighbor_k_max - target_k_min + 1;
                    const double local_fill =
                        static_cast<double>(occupied_in_range) /
                        static_cast<double>(denom_k);
                    if (local_fill <= params.unknown_sparse_fill_thresh)
                        sparse_keys.push_back(nb);
                }
            }

            if (total_neighbors == 0) return 0.0;
            return static_cast<double>(sparse_keys.size()) /
                   static_cast<double>(total_neighbors);
        };

        std::vector<PillarKey> sparse_keys;
        for (const PillarKey &key : unknown_candidate_keys)
        {
            const double rho_unknown = sparseNeighborsOf(key, sparse_keys);
            if (rho_unknown < params.unknown_ratio_thresh) continue;

            unknown_remove_keys.insert(key);
        }
    }

    // 최종 특징 분류까지 살아남은 pillar를 대상으로 주변 pillar의 바닥면 높이 평균의 median과 비교
    // 단, 적용대상은 아래와 같음
    // ---- 1. voxel 1개짜리 pillar에서 살아남은 voxel (바닥면으로 판정)
    // ---- 2. fill_ratio가 낮은 pillar에서 살아남은 k_max voxel (천장으로 판정)
    std::unordered_map<PillarKey, std::unordered_set<int64_t>, PillarKeyHash>
        height_remove_voxel_keys;
    if (needs_height_filter)
    {
        for (const auto &kv : height_filter_voxel_keys)
        {
            auto pillar_it = survived_map.find(kv.first);
            if (pillar_it == survived_map.end()) continue;

            double local_floor_z = 0.0;
            const bool has_local_floor =
                localBottomMedianZ(survived_map, kv.first, local_floor_z);

            for (const auto *vox : pillar_it->second.voxels)
            {
                if (!vox || kv.second.find(vox->k_index) == kv.second.end()) continue;
                if (!has_local_floor ||
                    meanZOfVoxel(vox) > local_floor_z + params.floor_height_max)
                {
                    height_remove_voxel_keys[kv.first].insert(vox->k_index);
                }
            }
        }
    }

    // ── 최종 output 생성 및 생존 feature 카운트 ──────────────────────────
    for (const auto &ep : emitted_points)
    {
        if (unknown_remove_keys.find(ep.key) != unknown_remove_keys.end())
        {
            out_fill_dynamic_count += 1 + ep.ds_removed;
            continue;
        }

        auto hr_it = height_remove_voxel_keys.find(ep.key);
        if (hr_it != height_remove_voxel_keys.end() &&
            hr_it->second.find(ep.voxel_k) != hr_it->second.end())
        {
            out_fill_dynamic_count += 1 + ep.ds_removed;
            continue;
        }

        output->push_back(ep.point);
        if (ep.kind == EmitKind::PLANAR)
        {
            out_planar_count += 1;
        }
        else if (ep.kind == EmitKind::CORNER)
        {
            out_corner_count += 1;
            out_corner_ds_removed += ep.ds_removed;
        }
        else
        {
            out_corner_count += 1;
            out_voxel_corner_count += 1;
            out_corner_ds_removed += ep.ds_removed;
        }
    }

    output->width=static_cast<uint32_t>(output->points.size());
    output->height=1; output->is_dense=true;
    return output;
}
