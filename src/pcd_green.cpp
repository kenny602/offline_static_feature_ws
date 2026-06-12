// pcd_green: 원본 PCD를 다운샘플링 후 전체 포인트를 초록색으로 저장
//
// 사용법:
//   ./pcd_green pcd_green_params.yaml

#include <pcl/io/pcd_io.h>
#include <pcl/point_cloud.h>
#include <pcl/point_types.h>
#include <pcl/filters/voxel_grid.h>

#include <fstream>
#include <iostream>
#include <string>
#include <cmath>

// ── 간단한 yaml 파서 ──────────────────────────────────────────────────────
static std::string trimStr(const std::string &s)
{
    size_t start = s.find_first_not_of(" \t\r\n");
    if (start == std::string::npos) return "";
    size_t end = s.find_last_not_of(" \t\r\n");
    return s.substr(start, end - start + 1);
}

struct GreenParams
{
    std::string input_pcd;
    std::string output_pcd;
    float       leaf_size = 0.05f;
};

static bool loadConfig(const std::string &path, GreenParams &p)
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
        size_t comment = line.find('#');
        if (comment != std::string::npos) line = line.substr(0, comment);
        line = trimStr(line);
        if (line.empty()) continue;

        size_t colon = line.find(':');
        if (colon == std::string::npos) continue;

        std::string key = trimStr(line.substr(0, colon));
        std::string val = trimStr(line.substr(colon + 1));
        if (key.empty() || val.empty()) continue;

        if      (key == "input_pcd")  p.input_pcd  = val;
        else if (key == "output_pcd") p.output_pcd = val;
        else if (key == "leaf_size")  p.leaf_size  = std::stof(val);
        else
            std::cerr << "[config] 알 수 없는 키 무시: " << key << "\n";
    }
    return true;
}

// ─────────────────────────────────────────────────────────────────────────

int main(int argc, char **argv)
{
    std::string config_path = "pcd_green_params.yaml";
    if (argc >= 2) config_path = argv[1];

    std::cout << "\n[config 파일] " << config_path << "\n";

    GreenParams p;
    if (!loadConfig(config_path, p)) return 1;

    if (p.input_pcd.empty())
    { std::cerr << "[오류] input_pcd 경로가 설정되지 않았습니다.\n"; return 1; }
    if (p.output_pcd.empty())
    { std::cerr << "[오류] output_pcd 경로가 설정되지 않았습니다.\n"; return 1; }

    std::cout << "\n[파라미터]\n"
              << "  input_pcd  = " << p.input_pcd  << "\n"
              << "  output_pcd = " << p.output_pcd << "\n"
              << "  leaf_size  = " << p.leaf_size  << " m"
              << (p.leaf_size <= 0.0f ? "  (다운샘플링 없음)\n" : "\n")
              << "\n";

    // ── 로드 ─────────────────────────────────────────────────────────────
    std::cout << "[1/3] PCD 로드 중 ...\n";
    pcl::PointCloud<pcl::PointXYZ>::Ptr cloud(new pcl::PointCloud<pcl::PointXYZ>());
    if (pcl::io::loadPCDFile<pcl::PointXYZ>(p.input_pcd, *cloud) < 0)
    { std::cerr << "  오류: 파일을 열 수 없습니다.\n"; return 1; }
    std::cout << "  포인트 수: " << cloud->size() << "\n\n";

    // ── 다운샘플링 ────────────────────────────────────────────────────────
    if (p.leaf_size > 0.0f)
    {
        std::cout << "[2/3] VoxelGrid 다운샘플링 중 (leaf="
                  << p.leaf_size << "m) ...\n";
        pcl::PointCloud<pcl::PointXYZ>::Ptr ds(new pcl::PointCloud<pcl::PointXYZ>());
        pcl::VoxelGrid<pcl::PointXYZ> vg;
        vg.setInputCloud(cloud);
        vg.setLeafSize(p.leaf_size, p.leaf_size, p.leaf_size);
        vg.filter(*ds);
        std::cout << "  " << cloud->size() << " → " << ds->size() << " 포인트\n\n";
        cloud = ds;
    }
    else
    {
        std::cout << "[2/3] 다운샘플링 없이 색상 변환만 수행\n\n";
    }

    // ── 초록색 변환 + 저장 ────────────────────────────────────────────────
    std::cout << "[3/3] 초록색 변환 후 저장 중: " << p.output_pcd << " ...\n";
    pcl::PointCloud<pcl::PointXYZRGB>::Ptr green(
        new pcl::PointCloud<pcl::PointXYZRGB>());
    green->reserve(cloud->size());

    for (const auto &pt : cloud->points)
    {
        if (!std::isfinite(pt.x) || !std::isfinite(pt.y) || !std::isfinite(pt.z))
            continue;
        pcl::PointXYZRGB p;
        p.x=pt.x; p.y=pt.y; p.z=pt.z;
        p.r=0; p.g=255; p.b=0;
        green->push_back(p);
    }
    green->width    = static_cast<uint32_t>(green->points.size());
    green->height   = 1;
    green->is_dense = true;

    if (pcl::io::savePCDFileBinary(p.output_pcd, *green) < 0)
    { std::cerr << "  오류: 저장 실패.\n"; return 1; }

    std::cout << "  저장 완료. 출력 포인트 수: " << green->size() << "\n\n";
    return 0;
}