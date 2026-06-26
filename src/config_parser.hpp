#pragma once

#include "types.hpp"
#include <fstream>
#include <sstream>
#include <string>
#include <iostream>
#include <cmath>

// ─────────────────────────────────────────────────────────────────────────
//  key: value 형식의 config 파일 파서
//  - '#' 으로 시작하는 줄은 주석
//  - 빈 줄 무시
//  - 값 뒤 '#' 이후는 인라인 주석으로 처리
// ─────────────────────────────────────────────────────────────────────────
static std::string trimStr(const std::string &s)
{
    size_t start = s.find_first_not_of(" \t\r\n");
    if (start == std::string::npos) return "";
    size_t end = s.find_last_not_of(" \t\r\n");
    return s.substr(start, end - start + 1);
}

static bool loadConfig(const std::string &path,
                       ClassifyParams   &params,
                       std::string      &input_pcd,
                       std::string      &output_pcd)
{
    std::ifstream f(path);
    if (!f.is_open())
    {
        std::cerr << "[config] 파일을 열 수 없습니다: " << path << "\n";
        return false;
    }

    std::string line;
    while (std::getline(f, line))
    {
        // 인라인 주석 제거
        size_t comment = line.find('#');
        if (comment != std::string::npos)
            line = line.substr(0, comment);

        line = trimStr(line);
        if (line.empty()) continue;

        size_t colon = line.find(':');
        if (colon == std::string::npos) continue;

        std::string key = trimStr(line.substr(0, colon));
        std::string val = trimStr(line.substr(colon + 1));
        if (key.empty() || val.empty()) continue;

        // I/O 경로
        if      (key == "input_pcd")       input_pcd                = val;
        else if (key == "output_pcd")      output_pcd               = val;
        // 전처리 - 다운샘플링
        else if (key == "use_planar_downsample") params.use_planar_downsample = std::stoi(val);
        else if (key == "planar_leaf")     params.planar_leaf       = std::stof(val);
        // 전처리 - RANSAC 좌표계 정렬
        else if (key == "use_floor_align")     params.use_floor_align     = std::stoi(val);
        else if (key == "floor_ransac_thresh") params.floor_ransac_thresh = std::stof(val);
        else if (key == "floor_z_percentile")  params.floor_z_percentile  = std::stof(val);
        else if (key == "floor_ransac_iters")  params.floor_ransac_iters  = std::stoi(val);
        // Voxel PCA - 동적 객체 제거
        else if (key == "use_voxel_filter")    params.use_voxel_filter    = std::stoi(val);
        else if (key == "voxel_s_thresh")      params.voxel_s_thresh      = std::stod(val);
        // [실험용] 천장 없는 환경 시뮬레이션
        else if (key == "simulate_no_ceiling")      params.simulate_no_ceiling      = std::stoi(val);
        else if (key == "ceiling_cut_percentile")   params.ceiling_cut_percentile   = std::stof(val);
        // Span 필터 - 천장 & 바닥 사이 객체 제거
        else if (key == "use_span_filter")     params.use_span_filter     = std::stoi(val);
        else if (key == "H_min_voxel")         params.H_min_voxel         = std::stoi(val);
        else if (key == "use_low_object_filter") params.use_low_object_filter = std::stoi(val);
        else if (key == "height_min")          params.height_min          = std::stod(val);
        else if (key == "gap_min_voxel")       params.gap_min_voxel       = std::stoi(val);
        else if (key == "fill_ratio_thresh")   params.fill_ratio_thresh   = std::stod(val);
        else if (key == "horiz_normal_thresh") params.horiz_normal_thresh = std::stod(val);
        else if (key == "use_floor_height_filter") params.use_floor_height_filter = std::stoi(val);
        else if (key == "floor_height_radius")     params.floor_height_radius     = std::stoi(val);
        else if (key == "floor_height_max")        params.floor_height_max        = std::stod(val);
        // 천장 없음 분기: φ 통계 기반 벽 pillar 판정
        else if (key == "use_phi_weight")      params.use_phi_weight      = std::stoi(val);
        else if (key == "phi_mean_thresh")     params.phi_mean_thresh     = std::stod(val);
        else if (key == "phi_std_thresh")      params.phi_std_thresh      = std::stod(val);
        // Unknown-space proxy 필터
        else if (key == "use_unknown_space_filter") params.use_unknown_space_filter = std::stoi(val);
        else if (key == "unknown_radius")           params.unknown_radius           = std::stoi(val);
        else if (key == "unknown_ratio_thresh")     params.unknown_ratio_thresh     = std::stod(val);
        else if (key == "unknown_sparse_fill_thresh") params.unknown_sparse_fill_thresh = std::stod(val);
        // Voxel / Pillar
        else if (key == "voxel_size")      params.voxel_size        = std::stof(val);
        else if (key == "n_voxel_min")     params.n_voxel_min       = std::stoi(val);
        else if (key == "n_pillar_min")    params.n_pillar_min      = std::stoi(val);
        // Idea 1 - Pillar PCA - 동적 객체 제거
        else if (key == "s_thresh")        params.s_thresh          = std::stod(val);
        // Idea 2
        else if (key == "use_weight")      params.use_weight        = std::stoi(val);
        else if (key == "n_ref")           params.n_ref             = std::stod(val);
        else if (key == "mu_thresh")       params.mu_thresh         = std::stod(val);
        else if (key == "sigma_thresh")    params.sigma_thresh      = std::stod(val);
        // Corner 추가 판별
        else if (key == "use_voxel_corner")    params.use_voxel_corner    = std::stoi(val);
        else if (key == "corner_multiplier")   params.corner_multiplier   = std::stod(val);
        // Corner 다운샘플링 (FPS)
        else if (key == "use_corner_downsample") params.use_corner_downsample = std::stoi(val);
        // [신규] Geometric primitive map (per-class voxel filter)
        else if (key == "enable_primitive_map") params.enable_primitive_map = std::stoi(val);
        else if (key == "v_store_surface")      params.v_store_surface      = std::stof(val);
        else if (key == "v_store_edge")         params.v_store_edge         = std::stof(val);
        else if (key == "min_points_per_cell")  params.min_points_per_cell  = std::stoi(val);
        // [신규] Corner 오탐 정정 (2D 수평 self-gate)
        else if (key == "enable_corner_refine") params.enable_corner_refine = std::stoi(val);
        else if (key == "corner_self_thresh")   params.corner_self_thresh   = std::stod(val);
        else
            std::cerr << "[config] 알 수 없는 키 무시: " << key << "\n";
    }
    return true;
}

static void printConfig(const ClassifyParams &params,
                        const std::string    &input_pcd,
                        const std::string    &output_pcd)
{
    const double r2d = 180.0 / M_PI;

    std::cout << "\n[파라미터]\n"
              << "  input_pcd          = " << input_pcd  << "\n"
              << "  output_pcd         = " << output_pcd << "\n"
              << "  use_floor_align    = " << params.use_floor_align
              << (params.use_floor_align ? " (ON)\n" : " (OFF)\n");
 
    if (params.use_floor_align)
        std::cout << "  floor_z_percentile = " << params.floor_z_percentile  << " %\n"
                  << "  floor_ransac_thresh= " << params.floor_ransac_thresh << " m\n"
                  << "  floor_ransac_iters = " << params.floor_ransac_iters  << "\n";
 
    std::cout << "  use_voxel_filter   = " << params.use_voxel_filter
              << (params.use_voxel_filter ? " (ON)\n" : " (OFF)\n");
    if (params.use_voxel_filter)
        std::cout << "  voxel_s_thresh     = " << params.voxel_s_thresh
                  << "  (이 이상인 voxel → dynamic 제거)\n";

    std::cout << "  --- [실험용] 천장 없는 환경 시뮬레이션 ---\n"
              << "  simulate_no_ceiling     = " << params.simulate_no_ceiling
              << (params.simulate_no_ceiling ? " (ON)\n" : " (OFF)\n");
    if (params.simulate_no_ceiling)
        std::cout << "  ceiling_cut_percentile  = " << params.ceiling_cut_percentile
                  << " %  (z 상위 이 비율만큼 제거)\n";

    std::cout << "  use_span_filter    = " << params.use_span_filter
              << (params.use_span_filter ? " (ON)\n" : " (OFF)\n");
    if (params.use_span_filter)
        std::cout << "  H_min_voxel            = " << params.H_min_voxel
                  << "  (" << params.H_min_voxel * params.voxel_size << " m)\n"
                  << "  use_low_object_filter  = " << params.use_low_object_filter
                  << (params.use_low_object_filter ? " (ON)\n" : " (OFF)\n")
                  << "  height_min             = " << params.height_min
                  << " m  (바닥 부착 낮은 dense pillar 제거 기준)\n"
                  << "  gap_min_voxel          = " << params.gap_min_voxel
                  << "  (이 이상 빈 gap이면 아래 component 제거 후보)\n"
                  << "  fill_ratio_thresh      = " << params.fill_ratio_thresh
                  << "  (천장 있음 분기)\n"
                  << "  horiz_normal_thresh    = " << params.horiz_normal_thresh
                  << "  (α = |n̂ · ẑ| 이 이상 → 수평면 보존)\n"
                  << "  use_floor_height_filter = "
                  << params.use_floor_height_filter
                  << (params.use_floor_height_filter ? " (ON)\n" : " (OFF)\n")
                  << "  floor_height_radius     = "
                  << params.floor_height_radius << " pillar\n"
                  << "  floor_height_max        = "
                  << params.floor_height_max << " m\n"
                  << "  use_phi_weight         = " << params.use_phi_weight
                  << (params.use_phi_weight ? " (f(N) 가중 평균/분산)\n" : " (단순 평균/분산)\n")
                  << "  phi_mean_thresh        = " << params.phi_mean_thresh
                  << " rad (" << params.phi_mean_thresh * r2d << " deg, 천장 없음 분기)\n"
                  << "  phi_std_thresh         = " << params.phi_std_thresh
                  << " rad (" << params.phi_std_thresh * r2d << " deg, 천장 없음 분기)\n"
                  << "  use_unknown_space_filter = " << params.use_unknown_space_filter
                  << (params.use_unknown_space_filter ? " (ON)\n" : " (OFF)\n");

    if (params.use_span_filter && params.use_unknown_space_filter)
        std::cout << "  unknown_radius         = " << params.unknown_radius
                  << " pillar\n"
                  << "  unknown_ratio_thresh   = " << params.unknown_ratio_thresh << "\n"
                  << "  unknown_sparse_fill_thresh = "
                  << params.unknown_sparse_fill_thresh << "\n";
 
    std::cout << "  voxel_size         = " << params.voxel_size   << " m\n"
              << "  n_voxel_min        = " << params.n_voxel_min  << "\n"
              << "  n_pillar_min       = " << params.n_pillar_min << "\n"
              << "  s_thresh           = " << params.s_thresh     << "\n"
              << "  use_weight         = " << params.use_weight
              << (params.use_weight ? " (f(N) 가중 평균/분산)\n" : " (단순 평균/분산)\n")
              << "  n_ref              = " << params.n_ref
              << (params.use_weight ? "\n" : "  ← use_weight=0 이므로 미사용\n")
              << "  mu_thresh          = " << params.mu_thresh
              << " rad (" << params.mu_thresh * r2d << " deg)\n"
              << "  sigma_thresh       = " << params.sigma_thresh
              << " rad (" << params.sigma_thresh * r2d << " deg)\n\n"
              << "  use_voxel_corner   = " << params.use_voxel_corner
              << (params.use_voxel_corner ? " (ON)\n" : " (OFF)\n");
    if (params.use_voxel_corner)
        std::cout << " corner_multiplier = " << params.corner_multiplier << "\n";
 
    std::cout << "  use_corner_downsample = " << params.use_corner_downsample
              << (params.use_corner_downsample ? " (ON, Centroid)\n" : " (OFF)\n");

    std::cout << "  use_planar_downsample = " << params.use_planar_downsample
              << (params.use_planar_downsample ? " (ON, ApproximateVoxelGrid)\n" : " (OFF)\n");
    if (params.use_planar_downsample)
        std::cout << "  planar_leaf        = " << params.planar_leaf << " m\n";

    std::cout << "  enable_primitive_map  = " << params.enable_primitive_map
              << (params.enable_primitive_map ? " (ON)\n" : " (OFF)\n");
    if (params.enable_primitive_map)
        std::cout << "  v_store_surface    = " << params.v_store_surface << " m\n"
                  << "  v_store_edge       = " << params.v_store_edge << " m\n"
                  << "  min_points_per_cell= " << params.min_points_per_cell << "\n";

    std::cout << "  enable_corner_refine  = " << params.enable_corner_refine
              << (params.enable_corner_refine ? " (ON)\n" : " (OFF)\n");
    if (params.enable_corner_refine)
        std::cout << "  corner_self_thresh = " << params.corner_self_thresh
                  << "  (e2d < 이 값 → 단일 벽 corner를 planar로 정정)\n";

    std::cout << "\n";
}
