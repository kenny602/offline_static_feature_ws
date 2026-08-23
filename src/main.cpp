#include "types.hpp"
#include "config_parser.hpp"
#include "voxel_map.hpp"
#include "pillar_pca.hpp"

#include <pcl/io/pcd_io.h>
#include <pcl/point_cloud.h>
#include <pcl/point_types.h>
#include <pcl/filters/approximate_voxel_grid.h>

#include <fstream>
#include <iostream>
#include <string>
#include <chrono>
#include <vector>
#include <algorithm>
#include <cmath>
#include <limits>

struct Stats { double min, mean, median, max; };
static Stats computeStats(std::vector<double> &v)
{
    Stats s{};
    if (v.empty()) return s;
    std::sort(v.begin(), v.end());
    s.min=v.front(); s.max=v.back();
    s.median=v[v.size()/2];
    double sum=0; for (double x:v) sum+=x;
    s.mean=sum/static_cast<double>(v.size());
    return s;
}
static void printStats(const std::string &label, std::vector<double> &v,
                       double scale=1.0, const std::string &unit="")
{
    if (v.empty()) { std::cout<<"  "<<label<<": (데이터 없음)\n"; return; }
    Stats s=computeStats(v);
    std::cout << "  " << label << (unit.empty()?"":" ["+unit+"]") << ":\n"
              << "    min    = " << s.min   *scale << "\n"
              << "    mean   = " << s.mean  *scale << "\n"
              << "    median = " << s.median*scale << "\n"
              << "    max    = " << s.max   *scale << "\n";
}

static std::string addSuffixBeforeExtension(const std::string &path,
                                            const std::string &suffix)
{
    const size_t slash = path.find_last_of('/');
    const size_t dot = path.find_last_of('.');
    if (dot == std::string::npos ||
        (slash != std::string::npos && dot < slash))
        return path + suffix;
    return path.substr(0, dot) + suffix + path.substr(dot);
}

// 클래스 색(rgb)으로 corner / surface를 나눈다. intensity 배열도 같은 순서로
// 함께 분배해 cloud와 인덱스 대응을 유지한다.
static void splitFeatureClasses(const ClassifiedCloud &features,
                                ClassifiedCloud &corners,
                                ClassifiedCloud &surfaces)
{
    corners.cloud.reset(new pcl::PointCloud<pcl::PointXYZRGB>());
    surfaces.cloud.reset(new pcl::PointCloud<pcl::PointXYZRGB>());
    corners.intensity.clear();
    surfaces.intensity.clear();

    const size_t n = features.cloud ? features.cloud->size() : 0;
    corners.cloud->reserve(n);
    surfaces.cloud->reserve(n);
    corners.intensity.reserve(n);
    surfaces.intensity.reserve(n);

    for (size_t i = 0; i < n; ++i)
    {
        const auto &pt = features.cloud->points[i];
        const bool is_surface =
            pt.r > 200 && pt.g > 200 && pt.b > 200;
        ClassifiedCloud &dst = is_surface ? surfaces : corners;
        dst.cloud->push_back(pt);
        dst.intensity.push_back(
            (i < features.intensity.size()) ? features.intensity[i] : 0.0f);
    }

    for (ClassifiedCloud *c : {&corners, &surfaces})
    {
        c->cloud->width    = static_cast<uint32_t>(c->cloud->size());
        c->cloud->height   = 1;
        c->cloud->is_dense = true;
    }
}

// 빈 클라우드용 헤더. PCL은 rgb 필드를 TYPE U 로 기록하므로 그 포맷을 따른다.
static bool writeEmptyFeaturePCD(const std::string &path, int output_point_type)
{
    std::ofstream out(path.c_str(), std::ios::out | std::ios::trunc);
    if (!out.is_open())
        return false;
    const bool as_intensity = (output_point_type == 1);
    out << "# .PCD v0.7 - Point Cloud Data file format\n"
        << "VERSION 0.7\n"
        << "FIELDS x y z " << (as_intensity ? "intensity" : "rgb") << "\n"
        << "SIZE 4 4 4 4\n"
        << "TYPE F F F "   << (as_intensity ? "F" : "U") << "\n"
        << "COUNT 1 1 1 1\n"
        << "WIDTH 0\n"
        << "HEIGHT 1\n"
        << "VIEWPOINT 0 0 0 1 0 0 0\n"
        << "POINTS 0\n"
        << "DATA ascii\n";
    return true;
}

// output_point_type: 0 = x y z rgb (PointXYZRGB), 1 = x y z intensity (PointXYZI)
static bool saveFeatureCloud(const std::string &path,
                             const ClassifiedCloud &fc,
                             int output_point_type)
{
    if (!fc.cloud || fc.cloud->empty())
        return writeEmptyFeaturePCD(path, output_point_type);

    try
    {
        if (output_point_type != 1)
            return pcl::io::savePCDFileBinary(path, *fc.cloud) >= 0;

        pcl::PointCloud<pcl::PointXYZI> out;
        out.resize(fc.cloud->size());
        for (size_t i = 0; i < fc.cloud->size(); ++i)
        {
            const pcl::PointXYZRGB &s = fc.cloud->points[i];
            pcl::PointXYZI &d = out.points[i];
            d.x = s.x; d.y = s.y; d.z = s.z;
            d.intensity = (i < fc.intensity.size()) ? fc.intensity[i] : 0.0f;
        }
        out.width    = static_cast<uint32_t>(out.size());
        out.height   = 1;
        out.is_dense = true;
        return pcl::io::savePCDFileBinary(path, out) >= 0;
    }
    catch (const std::exception &e)
    {
        std::cerr << "  예외: " << e.what() << "\n";
        return false;
    }
}
 
static bool saveNormalCloud(
    const std::string &path,
    const pcl::PointCloud<pcl::PointXYZRGBNormal>::Ptr &cloud)
{
    if (!cloud || cloud->empty())
    {
        std::ofstream out(path.c_str(), std::ios::out | std::ios::trunc);
        if (!out.is_open())
            return false;
        out << "# .PCD v0.7 - Point Cloud Data file format\n"
            << "VERSION 0.7\n"
            << "FIELDS x y z rgb normal_x normal_y normal_z curvature\n"
            << "SIZE 4 4 4 4 4 4 4 4\n"
            << "TYPE F F F F F F F F\n"
            << "COUNT 1 1 1 1 1 1 1 1\n"
            << "WIDTH 0\n"
            << "HEIGHT 1\n"
            << "VIEWPOINT 0 0 0 1 0 0 0\n"
            << "POINTS 0\n"
            << "DATA ascii\n";
        return true;
    }

    try
    {
        return pcl::io::savePCDFileBinary(path, *cloud) >= 0;
    }
    catch (const std::exception &e)
    {
        std::cerr << "  예외: " << e.what() << "\n";
        return false;
    }
}

int main(int argc, char **argv)
{
    std::string config_path = "params.yaml";
    if (argc >= 2) config_path = argv[1];
    std::cout << "\n[config 파일] " << config_path << "\n";
 
    ClassifyParams params;
    std::string input_pcd, output_pcd;
    if (!loadConfig(config_path, params, input_pcd, output_pcd)) return 1;
    if (input_pcd.empty())  { std::cerr<<"[오류] input_pcd 미설정\n";  return 1; }
    if (output_pcd.empty()) { std::cerr<<"[오류] output_pcd 미설정\n"; return 1; }
 
    printConfig(params, input_pcd, output_pcd);
 
    // ── [1/4] PCD 로드 ────────────────────────────────────────────────────
    std::cout << "[1/3] PCD 로드 중: " << input_pcd << " ...\n";

    // 입력에 intensity 필드가 있는지 헤더만 먼저 확인한다.
    // 없으면 PointXYZI 로드 시 intensity가 전부 0이 되므로 미리 경고한다.
    bool input_has_intensity = false;
    {
        pcl::PCDReader reader;
        pcl::PCLPointCloud2 header;
        Eigen::Vector4f origin;
        Eigen::Quaternionf orientation;
        int version = 0, data_type = 0;
        unsigned int data_idx = 0;
        if (reader.readHeader(input_pcd, header, origin, orientation,
                              version, data_type, data_idx) >= 0)
        {
            for (const auto &field : header.fields)
                if (field.name == "intensity") input_has_intensity = true;
        }
    }
    if (!input_has_intensity)
        std::cout << "  ※ 입력 PCD에 intensity 필드 없음 → intensity는 0으로 채워짐\n"
                  << (params.output_point_type == 1
                          ? "  ※ 경고: output_point_type=1 인데 입력에 intensity가 "
                            "없어 전부 0인 PCD가 저장됩니다.\n"
                          : "");

    pcl::PointCloud<pcl::PointXYZI>::Ptr cloud(new pcl::PointCloud<pcl::PointXYZI>());
    if (pcl::io::loadPCDFile<pcl::PointXYZI>(input_pcd, *cloud) < 0)
    { std::cerr<<"  오류: PCD 파일을 열 수 없습니다.\n"; return 1; }
    std::cout << "  로드 완료. 포인트 수: " << cloud->size() << "\n\n";
 
    // ── [2/4] RANSAC 바닥 보정 ────────────────────────────────────────────
    std::cout << "[2/3] RANSAC 바닥 보정 중 ...\n";
    Eigen::Matrix3f floor_R = Eigen::Matrix3f::Identity();
    float floor_z_ref = 0.0f;
    if (params.use_floor_align)
    {
        cloud = correctFloorAlignment(cloud, params, floor_R, floor_z_ref);
        std::cout << "  완료.\n";
    }
    else std::cout << "  use_floor_align=0, 생략\n";
    std::cout << "\n";
 
    // ── [2.2] [실험용] 천장 없는 환경 시뮬레이션 ──────────────────────────
    if (params.simulate_no_ceiling)
    {
        std::cout << "[2.2] [실험용] 천장 시뮬레이션 crop 중 ...\n";
        cloud = cropPointsAboveZ(cloud, params.ceiling_cut_percentile);
        std::cout << "\n";
    }
 
    // ── [3/3] Voxel / Pillar Map 구성 ────────────────────────────────────
    std::cout << "[3/3] Voxel / Pillar Map 구성 및 분류 중 ...\n";
    auto t0 = std::chrono::steady_clock::now();
 
    std::unordered_map<VoxelKey,  VoxelPoints, VoxelKeyHash>  voxel_map;
    std::unordered_map<PillarKey, PillarData,  PillarKeyHash> pillar_map;
    int voxel_min_removed=0;
    buildVoxelAndPillarMap(cloud, params, voxel_map, pillar_map,
                           voxel_min_removed);
 
    auto t1 = std::chrono::steady_clock::now();
    double ms1 = std::chrono::duration<double,std::milli>(t1-t0).count();
    size_t valid_voxel_count = 0;
    for (const auto &kv : pillar_map)
        valid_voxel_count += kv.second.voxels.size();
    std::cout << "  전체 voxel 수:  " << voxel_map.size()  << "\n"
              << "  유효 voxel 수:  " << valid_voxel_count
              << "  (n_voxel_min 통과)\n"
              << "  유효 pillar 수: " << pillar_map.size() << "\n"
              << "  map 구성 시간: " << ms1 << " ms\n\n";
 
    // ── 통계 수집 ─────────────────────────────────────────────────────────
    std::vector<double> all_S;
    std::vector<double> voxel_S_all;
    std::vector<double> static_mu, static_sigma;
    std::vector<double> planar_mu, planar_sigma;
    std::vector<double> corner_mu, corner_sigma;
    std::vector<double> kspan_all;          // pillar k_span 분포
    std::vector<double> fill_ratio_all;     // pillar occupied_ratio 분포
 
    // ── [신규] fill_ratio 높은 pillar의 φ 통계 (k_min/k_max 포함 vs 제외)
    // 벽 pillar의 천장 voxel이 φ에 미치는 영향 분석용
    std::vector<double> phi_all_mean_incl;    // k_min & k_max 포함 φ 평균
    std::vector<double> phi_all_std_incl;     // k_min & k_max 포함 φ std
    std::vector<double> phi_all_mean_excl;    // k_min & k_max 제외 φ 평균
    std::vector<double> phi_all_std_excl;     // k_min & k_max 제외 φ std
 
    const Eigen::Vector3d z_ax(0.0, 0.0, 1.0);
 
    for (const auto &kv : pillar_map)
    {
        const PillarData &p = kv.second;
 
        // pillar S
        PCAResult pca = computePillarPCA(p);
        if (pca.valid) all_S.push_back(pca.S);
 
        if (pca.valid && pca.S < params.s_thresh)
        {
            NormalConsistency nc = computeNormalConsistency(
                p, params.use_weight, params.n_ref);
            if (nc.valid)
            {
                static_mu.push_back(nc.mu_theta);
                static_sigma.push_back(nc.sigma_theta);
                Label lbl = classifyPillar(pca, nc, params);
                if (lbl == Label::PLANAR)
                { planar_mu.push_back(nc.mu_theta); planar_sigma.push_back(nc.sigma_theta); }
                else if (lbl == Label::CORNER)
                { corner_mu.push_back(nc.mu_theta); corner_sigma.push_back(nc.sigma_theta); }
            }
        }
 
        // voxel S
        for (const auto *vox : p.voxels)
        {
            if (!vox || static_cast<int>(vox->points.size()) < params.n_voxel_min) continue;
            PCAResult vr = computeVoxelPCA(*vox);
            if (vr.valid) voxel_S_all.push_back(vr.S);
        }
 
        // k_span, fill_ratio (voxels 기준)
        if (!p.voxels.empty())
        {
            int64_t k_min_idx = std::numeric_limits<int64_t>::max();
            int64_t k_max_idx = std::numeric_limits<int64_t>::lowest();
            const VoxelPoints *vox_bot_s = nullptr;
            const VoxelPoints *vox_top_s = nullptr;
            for (const auto *vox : p.voxels)
            {
                if (!vox) continue;
                if (vox->k_index < k_min_idx) { k_min_idx = vox->k_index; vox_bot_s = vox; }
                if (vox->k_index > k_max_idx) { k_max_idx = vox->k_index; vox_top_s = vox; }
            }
            int64_t k_span = k_max_idx - k_min_idx + 1;
            kspan_all.push_back(static_cast<double>(k_span));
            double fr = 0.0;
            if (k_span > 0)
            {
                fr = static_cast<double>(p.voxels.size()) /
                     static_cast<double>(k_span);
                fill_ratio_all.push_back(fr);
            }
 
            // ── φ 통계: fill_ratio 높은 pillar 대상 ───────────────────────
            if (fr > params.fill_ratio_thresh && p.voxels.size() >= 2)
            {
                auto phiOfVoxel = [&](const VoxelPoints *vox) -> double
                {
                    if (!vox) return -1.0;
                    PCAResult vr = computeVoxelPCA(*vox);
                    if (!vr.valid) return -1.0;
                    double a = std::fabs(vr.n_min.dot(z_ax));
                    a = std::min(1.0, std::max(0.0, a));
                    return std::asin(a);   // [0, π/2]: 0° → 수직, 90° → 수평
                };
 
                // (A) k_min & k_max 포함: 모든 voxel
                {
                    std::vector<double> phis;
                    phis.reserve(p.voxels.size());
                    for (const auto *vox : p.voxels)
                    {
                        double ph = phiOfVoxel(vox);
                        if (ph >= 0.0) phis.push_back(ph);
                    }
                    if (phis.size() >= 2)
                    {
                        double sm=0; for (double ph:phis) sm+=ph;
                        double mn = sm/phis.size();
                        double vr2=0; for (double ph:phis){double d=ph-mn; vr2+=d*d;}
                        phi_all_mean_incl.push_back(mn);
                        phi_all_std_incl.push_back(std::sqrt(vr2/phis.size()));
                    }
                }
 
                // (B) k_min & k_max 제외: 중간 voxel만
                {
                    std::vector<double> phis;
                    phis.reserve(p.voxels.size());
                    for (const auto *vox : p.voxels)
                    {
                        if (!vox || vox == vox_bot_s || vox == vox_top_s) continue;
                        double ph = phiOfVoxel(vox);
                        if (ph >= 0.0) phis.push_back(ph);
                    }
                    if (phis.size() >= 2)
                    {
                        double sm=0; for (double ph:phis) sm+=ph;
                        double mn = sm/phis.size();
                        double vr2=0; for (double ph:phis){double d=ph-mn; vr2+=d*d;}
                        phi_all_mean_excl.push_back(mn);
                        phi_all_std_excl.push_back(std::sqrt(vr2/phis.size()));
                    }
                }
            }
        }
    }

    // ── 분류 수행 ─────────────────────────────────────────────────────────
    auto t2 = std::chrono::steady_clock::now();

    int planar_cnt=0, corner_cnt=0;
    int voxel_dyn_cnt=0, pillar_min_cnt=0, pillar_dyn_cnt=0;
    int span_dyn_cnt=0, fill_dyn_cnt=0;
    int voxel_corner_cnt=0, wall_pillar_cnt=0;
    int corner_refined_cnt=0;

    auto result = classifyAllPillars(
        pillar_map, params,
        floor_z_ref,
        planar_cnt, corner_cnt,
        voxel_dyn_cnt, pillar_min_cnt, pillar_dyn_cnt,
        span_dyn_cnt,  fill_dyn_cnt,
        voxel_corner_cnt, wall_pillar_cnt,
        corner_refined_cnt);

    auto t3 = std::chrono::steady_clock::now();
    double ms2 = std::chrono::duration<double,std::milli>(t3-t2).count();

    // ── 통계 출력 ─────────────────────────────────────────────────────────
    const double r2d = 180.0/M_PI;

    std::cout << "[통계]\n"
              << "  --- S (pillar 단위) ---\n";
    printStats("S_pillar", all_S);

    std::cout << "\n  --- S (voxel 단위) ---\n";
    printStats("S_voxel", voxel_S_all);
    if (params.use_voxel_filter)
        std::cout << "    → voxel_s_thresh = " << params.voxel_s_thresh << " 기준\n";

    std::cout << "\n  --- k_span (pillar 단위, voxel 수) ---\n";
    printStats("k_span", kspan_all);
    if (params.use_span_filter)
        std::cout << "    → H_min_voxel = " << params.H_min_voxel
                  << " (" << params.H_min_voxel * params.voxel_size << " m) 기준\n";

    std::cout << "\n  --- occupied_ratio (pillar 단위) ---\n";
    printStats("fill_ratio", fill_ratio_all);
    if (params.use_span_filter)
        std::cout << "    → fill_ratio_thresh = " << params.fill_ratio_thresh << " 기준\n";

    std::cout << "\n  --- μ_θ / σ_θ (S 통과 전체) ---\n";
    printStats("mu_theta",    static_mu,    r2d, "deg");
    printStats("sigma_theta", static_sigma, r2d, "deg");

    std::cout << "\n  --- μ_θ / σ_θ (PLANAR) ---\n";
    printStats("mu_theta",    planar_mu,    r2d, "deg");
    printStats("sigma_theta", planar_sigma, r2d, "deg");

    std::cout << "\n  --- μ_θ / σ_θ (CORNER) ---\n";
    printStats("mu_theta",    corner_mu,    r2d, "deg");
    printStats("sigma_theta", corner_sigma, r2d, "deg");

    // ── [신규] fill_ratio 높은 pillar의 φ 통계 ─────────────────────────────
    std::cout << "\n  --- φ 통계 (fill_ratio > " << params.fill_ratio_thresh
              << " pillar 대상, 총 " << phi_all_mean_incl.size() << "개) ---\n"
              << "  ※ φ_v = arcsin(|n̂_v · ẑ|): 0° → 수직면(벽), 90° → 수평면(바닥/천장)\n\n";
 
    // k_min & k_max 포함
    std::cout << "  [k_min & k_max 포함 (전체 voxel)]\n";
    printStats("phi_mean",  phi_all_mean_incl, r2d, "deg");
    printStats("phi_std",   phi_all_std_incl,  r2d, "deg");
 
    // k_min & k_max 제외
    std::cout << "\n  [k_min & k_max 제외 (중간 voxel만)]\n";
    printStats("phi_mean",  phi_all_mean_excl, r2d, "deg");
    printStats("phi_std",   phi_all_std_excl,  r2d, "deg");
 
    if (!phi_all_mean_incl.empty() && !phi_all_mean_excl.empty())
    {
        auto meanOf = [](const std::vector<double> &v) {
            double s=0; for (double x:v) s+=x; return s/v.size();
        };
        double d_mean = (meanOf(phi_all_mean_incl) - meanOf(phi_all_mean_excl)) * r2d;
        double d_std  = (meanOf(phi_all_std_incl)  - meanOf(phi_all_std_excl))  * r2d;
        std::cout << "\n  → 포함 vs 제외 mean 차이: " << d_mean << " deg"
                  << "  (양수 = k_min/k_max 수평 voxel이 φ_mean을 올림)\n"
                  << "  → 포함 vs 제외 std  차이: " << d_std  << " deg\n"
                  << "  ※ phi_mean_thresh = " << params.phi_mean_thresh * r2d << " deg, "
                  << "phi_std_thresh = " << params.phi_std_thresh * r2d << " deg\n";
    }

    // 여기부터 기존 코드

    int total = planar_cnt+corner_cnt
                +voxel_min_removed
                +voxel_dyn_cnt+pillar_min_cnt+pillar_dyn_cnt
                +span_dyn_cnt +fill_dyn_cnt;

    std::cout << "\n  --- 분류 결과 (포인트 기준) ---\n"
              << "    Planar        (흰색): " << planar_cnt
              << "  (" << (total>0?100.0*planar_cnt/total:0.0) << " %)\n"
              << "    Corner pillar (파랑): " << corner_cnt - voxel_corner_cnt
              << "  (" << (total>0?100.0*(corner_cnt-voxel_corner_cnt)/total:0.0) << " %)\n"
              << "    Corner voxel  (빨강): " << voxel_corner_cnt
              << "  (" << (total>0?100.0*voxel_corner_cnt/total:0.0) << " %)\n";

    if (params.enable_corner_refine)
        std::cout << "    [corner refine] 2D self-gate로 corner→planar 정정: "
                  << corner_refined_cnt << " 포인트 (e2d < "
                  << params.corner_self_thresh << ")\n";

    if (params.use_voxel_corner)
        std::cout << "    [voxel corner] 탐지 대상 벽 pillar 수: " << wall_pillar_cnt
                  << "  (is_wall_pillar=true AND PLANAR AND nc 유효)\n"
                  << "    [voxel corner] corner_multiplier = " << params.corner_multiplier << "\n"
                  << (wall_pillar_cnt == 0 ?
                      "    [voxel corner] ※ 탐지 대상 pillar 0개 → use_span_filter 확인 필요\n" : "");

    std::cout << "  --- 제거 ---\n"
              << "    n_voxel_min 제거:   " << voxel_min_removed
              << "  (" << (total>0?100.0*voxel_min_removed/total:0.0) << " %)"
              << "  ← n_voxel_min=" << params.n_voxel_min << " 미만 voxel\n"
              << "    Voxel PCA 제거:      " << voxel_dyn_cnt
              << "  (" << (total>0?100.0*voxel_dyn_cnt/total:0.0) << " %)"
              << (params.use_voxel_filter?"\n":"  ← use_voxel_filter=0\n")
              << "    k_span 제거:         " << span_dyn_cnt
              << "  (" << (total>0?100.0*span_dyn_cnt/total:0.0) << " %)"
              << (params.use_span_filter?"\n":"  ← use_span_filter=0\n")
              << "    fill_ratio 사이 제거:" << fill_dyn_cnt
              << "  (" << (total>0?100.0*fill_dyn_cnt/total:0.0) << " %)"
              << (params.use_span_filter?"\n":"  ← use_span_filter=0\n")
              << "    n_pillar_min 제거:  " << pillar_min_cnt
              << "  (" << (total>0?100.0*pillar_min_cnt/total:0.0) << " %)"
              << "  ← n_pillar_min=" << params.n_pillar_min << " 미만 pillar\n"
              << "    Pillar PCA 제거:     " << pillar_dyn_cnt
              << "  (" << (total>0?100.0*pillar_dyn_cnt/total:0.0) << " %)"
              << "  ← s_thresh=" << params.s_thresh << " 기준\n"
              << "  분류 소요 시간: " << ms2 << " ms\n\n";

    // ── PCD 저장 ──────────────────────────────────────────────────────────
    std::cout << "결과 저장 중: " << output_pcd << " ...\n"
              << "  출력 필드: "
              << (params.output_point_type == 1 ? "x y z intensity\n"
                                                : "x y z rgb\n");
    if (!saveFeatureCloud(output_pcd, result, params.output_point_type))
    { std::cerr<<"  오류: PCD 저장 실패.\n"; return 1; }
    std::cout << "  저장 완료. 출력 포인트 수: " << result.cloud->size() << "\n";

    ClassifiedCloud corner_result;
    ClassifiedCloud surface_result;
    splitFeatureClasses(result, corner_result, surface_result);

    const std::string corner_output =
        addSuffixBeforeExtension(output_pcd, "_corner");
    const std::string surface_output =
        addSuffixBeforeExtension(output_pcd, "_surface");

    std::cout << "Corner line 저장 중: " << corner_output << " ...\n";
    if (!saveFeatureCloud(corner_output, corner_result, params.output_point_type))
    { std::cerr<<"  오류: corner PCD 저장 실패.\n"; return 1; }
    std::cout << "  저장 완료. corner 포인트 수: "
              << corner_result.cloud->size() << "\n";

    std::cout << "Planar surface 저장 중: " << surface_output << " ...\n";
    if (!saveFeatureCloud(surface_output, surface_result, params.output_point_type))
    { std::cerr<<"  오류: surface PCD 저장 실패.\n"; return 1; }
    std::cout << "  저장 완료. surface 포인트 수: "
              << surface_result.cloud->size() << "\n";

    // ── [신규] Geometric primitive map (per-class voxel filter) ────────────
    //   분류 voxel 캐시 PCA 재사용 + 클래스별 voxel filter로 primitive 생성.
    //   출력: <output>_surface_primitives.pcd / <output>_corner_primitives.pcd
    if (params.enable_primitive_map)
    {
        pcl::PointCloud<pcl::PointXYZRGBNormal>::Ptr surf_prim, edge_prim;
        int prim_surf = 0, prim_edge = 0, prim_rej = 0;
        // primitive map은 방향·residual을 담아야 하므로 output_point_type과
        // 무관하게 항상 PointXYZRGBNormal로 저장한다.
        buildPrimitiveMaps(result.cloud, voxel_map, params,
                           surf_prim, edge_prim,
                           prim_surf, prim_edge, prim_rej);

        std::cout << "[primitives] surface=" << prim_surf
                  << " (v_store=" << params.v_store_surface << " m), corner=" << prim_edge
                  << " (v_store=" << params.v_store_edge << " m), rejected(min_points<"
                  << params.min_points_per_cell << ")=" << prim_rej << "\n";

        const std::string surf_prim_out =
            addSuffixBeforeExtension(output_pcd, "_surface_primitives");
        const std::string edge_prim_out =
            addSuffixBeforeExtension(output_pcd, "_corner_primitives");

        std::cout << "Surface primitive 저장 중: " << surf_prim_out << " ...\n";
        if (!saveNormalCloud(surf_prim_out, surf_prim))
        { std::cerr<<"  오류: surface primitive PCD 저장 실패.\n"; return 1; }
        std::cout << "  저장 완료. surface primitive 수: " << surf_prim->size() << "\n";

        std::cout << "Corner primitive 저장 중: " << edge_prim_out << " ...\n";
        if (!saveNormalCloud(edge_prim_out, edge_prim))
        { std::cerr<<"  오류: corner primitive PCD 저장 실패.\n"; return 1; }
        std::cout << "  저장 완료. corner primitive 수: " << edge_prim->size() << "\n";
    }

    if (params.use_floor_align)
        std::cout << "  ※ 출력 PCD는 RANSAC 바닥 보정된 좌표계 기준\n";

    double total_ms=std::chrono::duration<double,std::milli>(t3-t0).count();
    std::cout << "\n전체 소요 시간: " << total_ms << " ms\n\n";
    return 0;
}
