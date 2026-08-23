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
포인트 대신 **edge/surface의 기하 정보**로 표현하는 간결한 *기하 특징 맵(geometric
feature map)*을 출력한다. 이를 통해 온라인 위치추정(localizer)이 매 프레임
기하를 다시 피팅하지 않고(프레임마다 k-NN PCA 불필요) 맵에 대해 point-to-plane /
point-to-edge 정합을 바로 수행할 수 있다.

기하 정보는 **분류 단계에서 이미 계산한 voxel별 PCA를 재사용**한다(두 번째 PCA
패스 없음):

- surface(평면): `normal = u3` (최소 고유값 고유벡터), `residual = λ3 / Σλ`
- corner(엣지):  `direction = u1` (최대 고유값 고유벡터), `residual = (λ2 + λ3) / Σλ`

centroid **위치**만 클래스별 voxel 필터 크기로 다시 리샘플하므로, surface와 edge
해상도는 서로 독립적인 하이퍼파라미터다. store 크기가 분류 `voxel_size`보다
작으면 voxel을 세분하고(부모 방향을 공유하는 dense한 위치들), 같으면 1:1로
매핑하며, 크면 voxel들을 병합한다(포인트 수 가중, 부호 정렬된 방향 평균). 살아남은
voxel 집합과 그 클래스는 최종 분류 클라우드에서 복원한다(색이 곧 클래스 태그이며,
이미 `_corner` / `_surface` 분리에서 쓰는 방식). 진입점:
`src/pillar_pca.cpp`의 `buildPrimitiveMaps()`.

#### 영어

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
| `enable_primitive_map` | `1`    | 기하 특징 맵 출력                          |
| `v_store_surface`      | `0.2`  | [m] surface 특징 voxel 필터 크기          |
| `v_store_edge`         | `0.05` | [m] corner/edge 특징 voxel 필터 크기      |
| `min_points_per_cell`  | `1`    | 포인트 수가 이 값 미만인 기하 특징 셀 제거     |

#### 영어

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

## Corner False-Positive Refinement (2D horizontal self-gate)

`pillar_classifier`는 CORNER로 분류된 pillar 중 **건물 벽면에서 normal fluctuation
때문에 잘못 corner로 잡힌 것(false positive)** 을 다시 surface(PLANAR)로 되돌린다.
진짜 corner는 두 평면이 만나는 교선(ㄴ자)이거나 기둥·표지판 같은 선형 구조(pole)인데,
오탐은 대부분 **하나의 큰 평면 내부의 normal 흔들림**이다.

판별은 pillar **자기 점 분포만** 사용한다(이웃 검사 없음 → online↔offline 라벨이
시점·밀도에 무관하게 일관 → data association / pose optimization에 유리):

1. 후보 pillar에서 **천장·바닥(최상단 `k_max`·최하단 `k_min` voxel)을 제외**한 중간
   voxel만 사용한다. (천장/바닥은 수평면이라 `(x,y)`로 퍼져 판별을 오염시키므로 제외.
   pillar는 voxel을 z로 쌓은 구조라 3D PCA가 항상 선형이어서 **수평 분포**를 봐야 한다.)
2. 중간 voxel 포인트의 **`(x,y)` 2×2 수평 공분산** 두 고윳값으로
   `e2d = λ_minor / λ_major ∈ [0,1]` 을 계산한다.
   - 직선(단일 벽)          → `e2d ≈ 0`  → **PLANAR로 정정** (순수 surface, voxel-corner 미탐지)
   - ㄴ자(corner)·원반(pole) → `e2d ≈ 1` → **CORNER 유지** (pole 자동 보존)
3. `e2d < corner_self_thresh` 이면 단일 벽으로 보고 강등한다. 중간 voxel이 2개 미만이라
   2×2가 정의되지 않으면 보수적으로 CORNER를 유지한다.

메인 dynamic-제거(sphericity) PCA는 건드리지 않는 독립 계산이며, CORNER 후보당
2×2 한 번이라 비용은 사실상 0이다. 진입점: `src/pillar_pca.cpp`의
`middleHorizontalRatio()` + `classifyAllPillars()` 내 CORNER 분기.

#### 영어

Alongside classification, `pillar_classifier` reverts **corner false positives on
building walls** — caused by per-voxel normal fluctuation inside a single large plane —
back to surface (PLANAR). A genuine corner is the intersection of two planes (an "L")
or a linear structure such as a pole/sign; the false positives are neither.

The test uses **only the pillar's own point distribution** (no neighborhood search, so
online and offline yield consistent labels regardless of viewpoint/density):

1. Exclude the **top (`k_max`) and bottom (`k_min`) voxels** (ceiling/floor) and keep the
   middle voxels. Ceiling/floor are horizontal surfaces that spread in `(x,y)` and would
   contaminate the test; a pillar is a vertical stack so its full 3D PCA is always linear,
   hence we look at the horizontal distribution.
2. From the middle points' **`(x,y)` 2×2 horizontal covariance**, compute
   `e2d = λ_minor / λ_major ∈ [0,1]`:
   - line (single wall)        → `e2d ≈ 0`  → **revert to PLANAR** (pure surface, no voxel-corner)
   - L (corner) / disk (pole)  → `e2d ≈ 1` → **keep CORNER** (poles preserved automatically)
3. Demote when `e2d < corner_self_thresh`; if fewer than 2 middle voxels make the 2×2
   undefined, keep CORNER (conservative).

This is independent of the dynamic-removal (sphericity) PCA and costs one 2×2 per corner
candidate. Entry point: `middleHorizontalRatio()` and the CORNER branch of
`classifyAllPillars()` in `src/pillar_pca.cpp`.

### Parameters (`params.yaml`)

| 키                     | 기본값  | 의미                                                       |
|------------------------|---------|------------------------------------------------------------|
| `enable_corner_refine` | `1`     | 2D self-gate로 corner 오탐을 surface로 정정                 |
| `corner_self_thresh`   | `0.15`  | `e2d`가 이 값 미만이면 단일 벽 → PLANAR (높일수록 더 정정)  |

#### 영어

| key                    | default | meaning                                                         |
|------------------------|---------|-----------------------------------------------------------------|
| `enable_corner_refine` | `1`     | revert corner false positives to surface via the 2D self-gate   |
| `corner_self_thresh`   | `0.15`  | demote to PLANAR when `e2d` is below this (higher = more)        |

## Output Point Type (rgb / intensity)

입력 PCD의 `intensity`는 로드 시점부터 `VoxelPoints::intensities`에 points와
같은 인덱스로 보존되어 출력까지 그대로 전달된다. 분류(PCA·normal 일관성·필터)는
intensity를 전혀 사용하지 않으므로 이 설정은 분류 결과를 바꾸지 않는다.

적용 대상은 `<output>.pcd` / `<output>_corner.pcd` / `<output>_surface.pcd` 세
파일이다. primitive map은 방향과 residual을 담아야 하므로 이 설정과 무관하게 항상
`PointXYZRGBNormal`로 저장된다.

입력에 `intensity` 필드가 없으면 (헤더를 먼저 읽어 확인) 경고를 출력하고 값은 0으로
채워진다.

### Parameters (`params.yaml`)

| 키                  | 기본값 | 의미                                              |
|---------------------|--------|---------------------------------------------------|
| `output_point_type` | `0`    | `0` = `x y z rgb` (클래스 색), `1` = `x y z intensity` |

#### 영어

| key                 | default | meaning                                                     |
|---------------------|---------|-------------------------------------------------------------|
| `output_point_type` | `0`     | `0` = `x y z rgb` (class color), `1` = `x y z intensity`     |

RViz tip: intensity 분포는 롱테일인 경우가 많다 (ETRI 노은역 맵 기준 median 29,
p99 270, max 11204). Intensity 채널 컬러링 시 min/max를 auto로 두면 대부분의 점이
한 색으로 뭉개지므로 `0 ~ p99` 정도로 수동 지정할 것.

## Data

Place local PCD input data under ignored data folders such as:

```text
src/input_pcd/
src/output_corner_define_pcd/
src/output_only_downsampled_pcd/
src/output_without_ceiling_pcd/
```
