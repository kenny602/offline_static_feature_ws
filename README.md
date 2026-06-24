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

분류된 포인트 클라우드와 함께, `pillar_classifier`는 살아남은 각 voxel을 원시
포인트 대신 **기하 프리미티브 하나**로 표현하는 간결한 *기하 특징 맵(geometric
feature map)*을 출력한다. 이를 통해 온라인 위치추정(localizer)이 매 프레임
기하를 다시 피팅하지 않고(프레임마다 k-NN PCA 불필요) 맵에 대해 point-to-plane /
point-to-line 정합을 바로 수행할 수 있다.

기하 정보는 **분류 단계에서 이미 계산한 voxel별 PCA를 재사용**한다(두 번째 PCA
패스 없음):

- surface(평면): `normal = u3` (최소 고유값 고유벡터), `residual = λ3 / Σλ`
- corner(엣지):  `direction = u1` (최대 고유값 고유벡터), `residual = (λ2 + λ3) / Σλ`

centroid **위치**만 클래스별 voxel 필터 크기로 다시 리샘플하므로, surface와 edge
해상도는 서로 독립적인 하이퍼파라미터다. store 크기가 분류 `voxel_size`보다
작으면 voxel을 세분하고(부모 방향을 공유하는 조밀한 위치들), 같으면 1:1로
매핑하며, 크면 voxel들을 병합한다(포인트 수 가중, 부호 정렬된 방향 평균). 살아남은
voxel 집합과 그 클래스는 최종 분류 클라우드에서 복원한다(색이 곧 클래스 태그이며,
이미 `_corner` / `_surface` 분리에서 쓰는 방식). 진입점:
`src/pillar_pca.cpp`의 `buildPrimitiveMaps()`.

---------------------------영어---------------------------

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

| 키                     | 기본값 | 의미                                            |
|------------------------|--------|-------------------------------------------------|
| `enable_primitive_map` | `1`    | 기하 프리미티브 맵 출력                          |
| `v_store_surface`      | `0.2`  | [m] surface 프리미티브 voxel 필터 크기          |
| `v_store_edge`         | `0.05` | [m] corner/edge 프리미티브 voxel 필터 크기      |
| `min_points_per_cell`  | `1`    | 포인트 수가 이 값 미만인 프리미티브 셀 제거     |

---------------------------영어---------------------------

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
