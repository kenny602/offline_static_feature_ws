# offline_static_feature_ws

Offline static feature extraction workspace for LiDAR point cloud maps.

This repository contains the source code and parameter files for pillar/voxel
based static feature extraction experiments. Large point cloud inputs,
generated PCD outputs, and local build products are intentionally excluded from
git.

## Build

```bash
cd ~/offline_static_feature_ws/src
mkdir -p build
cd build
cmake ..
make -j
```

## Main Targets

- `pillar_classifier`: pillar/voxel static feature classification
- `pcd_green`: utility executable for PCD coloring/processing

## Data

Place local PCD input data under ignored data folders such as:

```text
src/input_pcd/
src/output_corner_define_pcd/
src/output_only_downsampled_pcd/
src/output_without_ceiling_pcd/
```
