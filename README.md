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

## Geometric Primitive Map (per-class voxel filter)

Alongside the classified point cloud, `pillar_classifier` emits a compact
*geometric feature map* in which each surviving voxel becomes **one geometric
primitive** instead of raw points. This lets an online localizer run
point-to-plane / point-to-line matching directly against the map without
re-fitting geometry every frame (no per-frame k-NN PCA).

Geometry is **reused from the per-voxel PCA already computed during
classification** (no second PCA pass):

- surface (planar): `normal = u3` (smallest-eigenvalue eigenvector), `residual = λ3 / Σλ`
- corner (edge):    `direction = u1` (largest-eigenvalue eigenvector), `residual = (λ2 + λ3) / Σλ`

Only the centroid **position** is resampled to a per-class voxel-filter size, so
surface and edge resolutions are independent hyperparameters. When the store
size is smaller than the classification `voxel_size` the voxel is subdivided
(dense positions sharing the parent direction); equal maps 1:1; larger merges
voxels (point-count-weighted, sign-aligned direction average). The surviving
voxel set and its class are recovered from the final classified cloud (color is
the class tag, as the `_corner` / `_surface` split already uses). Entry point:
`buildPrimitiveMaps()` in `src/pillar_pca.cpp`.

### Parameters (`params.yaml`)

| key                    | default | meaning                                                  |
|------------------------|---------|----------------------------------------------------------|
| `enable_primitive_map` | `1`     | emit the geometric primitive map                         |
| `v_store_surface`      | `0.2`   | [m] surface primitive voxel-filter size                  |
| `v_store_edge`         | `0.05`  | [m] corner/edge primitive voxel-filter size              |
| `min_points_per_cell`  | `1`     | drop primitive cells with fewer points than this         |

### Outputs

- `<output>_surface_primitives.pcd`
- `<output>_corner_primitives.pcd`

Both are `PointXYZRGBNormal`: `XYZ = centroid`, `RGB = class color`
(white = surface, blue = corner), `Normal = u3` (surface) / `u1` (edge),
`curvature = residual`. In RViz, add a `PointCloud2` display (RGB) plus a
`Normals` display on the same topic to see orientation arrows.

## Data

Place local PCD input data under ignored data folders such as:

```text
src/input_pcd/
src/output_corner_define_pcd/
src/output_only_downsampled_pcd/
src/output_without_ceiling_pcd/
```
