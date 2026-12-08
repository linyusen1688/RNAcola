#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Spatial colocalization analysis with permutation testing.

支持中断后续算（checkpoint / resume）：

    * 每完成一个 permutation，就把这个基因对的「真实计数 + 零分布累计量
      + 已完成置换数」原子写入 checkpoint 文件
      （默认 <输出文件所在目录>/<输出文件名>.clscore.ckpt.npz）。
    * 再次运行同样的命令会自动命中 checkpoint，跳过已完成的置换继续计算。
    * 可以直接调大 --n-permutations 续算（在已完成的置换之后继续追加）。
    * 数据或关键参数变化时指纹不匹配，会自动忽略旧 checkpoint 并重算。
    * Ctrl+C / SIGTERM：等当前 permutation 算完 → 保存 checkpoint → 退出。

支持只计算指定的基因对：

    * --pair-file 指向一个两列 CSV（observe_gene, reference_gene）。
    * 每行会自动补上反向对，列表里列出的基因对全部输出（真实计数为 0 也保留）。
    * --no-reverse 只算文件里写的方向，不补反向对（(A,B) 与 (B,A) 数值恒等）。
    * 不传 --pair-file 时计算全部基因对，行为与原来完全一致。

用法示例：

    python cal_clscore.py \\
        -i transcripts.csv \\
        -o result.tsv \\
        --tile-size 100 \\
        --max-radius 2.0 \\
        --radius-step 0.2 \\
        --n-permutations 100 \\
        --permutation-mode cell_type \\
        --n-workers 5 \\
        --min-observe-count 5 \\
        --random-seed 42 \\
        --select-cell Gra Basal-1 Basal-2 Spi-1 Spi-2

只算部分基因对：

    python cal_clscore.py -i transcripts.csv -o result.tsv \\
        --pair-file pairs.csv --n-permutations 100

只算文件里写的方向（不补反向对）：

    python cal_clscore.py -i transcripts.csv -o result.tsv \\
        --pair-file pairs.csv --no-reverse --n-permutations 100
"""

import os
import argparse

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import csv
import json
import hashlib
import signal
import time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
from multiprocessing import shared_memory

import numpy as np
from scipy.spatial import cKDTree
from tqdm import tqdm


CHECKPOINT_VERSION = 1

# tile 内一次处理的 core 点数量上限，用于控制向量化时的内存峰值
CORE_BLOCK_SIZE = 4096


# ============================================================
# 0. 命令行参数解析
# ============================================================

def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description="Spatial colocalization analysis with permutation testing."
    )

    # 输入输出
    parser.add_argument(
        "-i", "--input", dest="input_file", type=str, required=True,
        help="Path to the input CSV file (transcripts/genes/cells)."
    )
    parser.add_argument(
        "-o", "--output", dest="output_file", type=str, required=True,
        help="Path to the output TSV file."
    )

    # 分块与半径参数
    parser.add_argument(
        "--tile-size", dest="tile_size", type=int, default=100,
        help="Tile size for spatial partitioning."
    )
    parser.add_argument(
        "--max-radius", dest="max_radius", type=float, default=2.0,
        help="Maximum radius for colocalization analysis."
    )
    parser.add_argument(
        "--radius-step", dest="radius_step", type=float, default=0.2,
        help="Step size between consecutive radii."
    )

    # 置换检验
    parser.add_argument(
        "--n-permutations", dest="n_permutations", type=int, default=100,
        help="Number of permutations."
    )
    parser.add_argument(
        "--permutation-mode", dest="permutation_mode", type=str,
        default="cell_type", choices=["global", "cell_type"],
        help="Permutation mode."
    )

    # 并行与阈值
    parser.add_argument(
        "--n-workers", dest="n_workers", type=int, default=5,
        help="Number of parallel workers."
    )
    parser.add_argument(
        "--min-observe-count", dest="min_observe_count", type=int, default=5,
        help="Minimum observed count threshold."
    )
    parser.add_argument(
        "--eps", dest="eps", type=float, default=1e-12,
        help="Numerical epsilon."
    )
    parser.add_argument(
        "--random-seed", dest="random_seed", type=int, default=42,
        help="Random seed."
    )

    # 选择细胞类型 (支持多个: --select-cell A B C, 或不传表示 None)
    parser.add_argument(
        "--select-cell", dest="select_cell", type=str, nargs="*", default=None,
        help="List of cell types to select. If omitted, all cell types are used."
    )

    # 只计算指定的基因对（两列 CSV），不传则计算全部基因对
    parser.add_argument(
        "--pair-file", dest="pair_file", type=str, default=None,
        help=(
            "CSV with two columns (observe_gene, reference_gene). "
            "Only these pairs are computed; the reverse pair is added automatically. "
            "If omitted, all gene pairs are computed."
        )
    )
    parser.add_argument(
        "--no-reverse", dest="no_reverse", action="store_true",
        help=(
            "With --pair-file: do NOT add the reverse pair, compute only the "
            "direction written in the file. (A,B) and (B,A) give identical "
            "numbers, so this avoids duplicated rows."
        )
    )

    # 断点续算
    parser.add_argument(
        "--checkpoint-dir", dest="checkpoint_dir", type=str, default=None,
        help="Directory for checkpoint files (default: directory of --output)."
    )
    parser.add_argument(
        "--checkpoint-every", dest="checkpoint_every", type=int, default=1,
        help="Write a checkpoint every N permutations (default: 1)."
    )
    parser.add_argument(
        "--no-resume", dest="resume", action="store_false", default=True,
        help="Ignore an existing checkpoint and start from scratch."
    )
    parser.add_argument(
        "--clear-checkpoint", dest="clear_checkpoint", action="store_true",
        help="Delete the checkpoint file after the result is written successfully."
    )

    return parser.parse_args(argv)


# ============================================================
# 1. Worker 全局变量（由 init_worker 填充）
# ============================================================

_WORKER_X = None
_WORKER_Y = None
_WORKER_REAL_IDS = None
_WORKER_RANDOM_IDS = None
_WORKER_RADII = None
_WORKER_N_RADII = 0
_WORKER_N_GENES = 0
_WORKER_SHM = []

# 目标基因对过滤（None = 计算全部基因对）
_WORKER_TARGET_GENE_MASK = None
_WORKER_TARGET_PAIR_IDS = None


# ============================================================
# 2. SharedMemory 工具
# ============================================================

def create_shared_array(array):
    """
    将 numpy array 放进 SharedMemory。

    返回：

        shm
        shape
        dtype
    """
    array = np.asarray(array)
    shm = shared_memory.SharedMemory(create=True, size=array.nbytes)
    shared_array = np.ndarray(array.shape, dtype=array.dtype, buffer=shm.buf)
    shared_array[:] = array
    return (shm, array.shape, array.dtype.str)


def attach_shared_array(shm_name, shape, dtype_str):
    """
    worker 中 attach SharedMemory。
    """
    shm = shared_memory.SharedMemory(name=shm_name)
    array = np.ndarray(shape, dtype=np.dtype(dtype_str), buffer=shm.buf)
    return shm, array


# ============================================================
# 3. Worker initializer
# ============================================================

def _ignore_sigint():
    """worker 忽略 Ctrl+C，由主进程统一决定何时优雅退出。"""
    try:
        signal.signal(signal.SIGINT, signal.SIG_IGN)
    except Exception:
        pass


def init_worker(
    x_shm_name, x_shape, x_dtype,
    y_shm_name, y_shape, y_dtype,
    real_shm_name, real_shape, real_dtype,
    random_shm_name, random_shape, random_dtype,
    radii, n_genes,
    target_gene_mask=None, target_pair_ids=None
):

    global _WORKER_X
    global _WORKER_Y
    global _WORKER_REAL_IDS
    global _WORKER_RANDOM_IDS
    global _WORKER_RADII
    global _WORKER_N_RADII
    global _WORKER_N_GENES
    global _WORKER_SHM
    global _WORKER_TARGET_GENE_MASK
    global _WORKER_TARGET_PAIR_IDS

    _ignore_sigint()

    shm, arr = attach_shared_array(x_shm_name, x_shape, x_dtype)
    _WORKER_SHM.append(shm)
    _WORKER_X = arr

    shm, arr = attach_shared_array(y_shm_name, y_shape, y_dtype)
    _WORKER_SHM.append(shm)
    _WORKER_Y = arr

    shm, arr = attach_shared_array(real_shm_name, real_shape, real_dtype)
    _WORKER_SHM.append(shm)
    _WORKER_REAL_IDS = arr

    shm, arr = attach_shared_array(random_shm_name, random_shape, random_dtype)
    _WORKER_SHM.append(shm)
    _WORKER_RANDOM_IDS = arr

    _WORKER_RADII = np.asarray(radii, dtype=np.float64)
    _WORKER_N_RADII = int(_WORKER_RADII.size)
    _WORKER_N_GENES = int(n_genes)

    _WORKER_TARGET_GENE_MASK = (
        None if target_gene_mask is None
        else np.asarray(target_gene_mask, dtype=bool)
    )
    _WORKER_TARGET_PAIR_IDS = (
        None if target_pair_ids is None
        else np.asarray(target_pair_ids, dtype=np.int64)
    )


# ============================================================
# 4. 读取 transcript
# ============================================================

# 常见的表头写法，命中即视为表头并跳过
_PAIR_HEADER_NAMES = {
    "observe_gene", "reference_gene", "gene", "gene_a", "gene_b",
    "gene1", "gene2", "obs", "ref", "a", "b", "observe", "reference",
    "gene_name_1", "gene_name_2", "gene_name", "target_a", "target_b",
}


def load_pair_file(path, add_reverse=True):
    """读取两列 CSV 基因对列表，返回 [(observe, reference), ...]。

    * 自动跳过空行、列数不足的行；
    * 首行若两个字段都命中常见表头写法，则视为表头跳过；
    * add_reverse=True（默认）时每一行都会额外补上反向对 (reference, observe)，
      保持原有「双向统计」语义；add_reverse=False 时只保留文件里写的方向；
    * 去重并保持首次出现的顺序。
    """

    raw_pairs = []

    with open(path, "r", newline="") as f:
        reader = csv.reader(f, delimiter=",")
        for line_no, row in enumerate(reader, 1):

            if len(row) < 2:
                continue

            a = row[0].strip()
            b = row[1].strip()

            if not a or not b:
                continue

            if line_no == 1 and a.lower() in _PAIR_HEADER_NAMES and b.lower() in _PAIR_HEADER_NAMES:
                continue

            raw_pairs.append((a, b))

    if not raw_pairs:
        raise ValueError(f"基因对文件为空或没有有效行：{path}")

    seen = set()
    pairs = []
    for a, b in raw_pairs:
        candidates = ((a, b), (b, a)) if add_reverse else ((a, b),)
        for candidate in candidates:
            if candidate not in seen:
                seen.add(candidate)
                pairs.append(candidate)

    return pairs


def load_transcripts(input_file, select_cell=None):

    genes = []
    xs = []
    ys = []
    cell_types = []

    with open(input_file, "r") as f:

        reader = csv.reader(
            f,
            delimiter=","
        )

        header = next(reader)

        for row in reader:

            # 需要用到第 0/1/2/5 列
            if len(row) < 6:
                continue

            gene = row[0]

            # ------------------------------------------------
            # 根据你的 CSV 实际列位置修改
            # ------------------------------------------------
            cell_type = row[5]

            try:

                x = float(row[1])
                y = float(row[2])

            except ValueError:

                continue

            if not np.isfinite(x):
                continue

            if not np.isfinite(y):
                continue

            # ------------------------------------------------
            # select_cell
            # ------------------------------------------------

            if select_cell is not None:

                if cell_type not in select_cell:
                    continue

            genes.append(gene)
            xs.append(x)
            ys.append(y)
            cell_types.append(cell_type)

    genes = np.asarray(
        genes,
        dtype=object
    )

    xs = np.asarray(
        xs,
        dtype=np.float32
    )

    ys = np.asarray(
        ys,
        dtype=np.float32
    )

    cell_types = np.asarray(
        cell_types,
        dtype=object
    )

    return (
        genes,
        xs,
        ys,
        cell_types
    )


# ============================================================
# 5. gene 编码
# ============================================================

def encode_genes(gene_names):

    unique_genes, gene_ids = np.unique(gene_names, return_inverse=True)

    return (
        unique_genes,
        gene_ids.astype(np.int32)
    )


# ============================================================
# 6. 置换（global / cell_type）
# ============================================================

def create_global_permutation(gene_ids, seed):
    rng = np.random.default_rng(seed)
    shuffled = gene_ids.copy()
    rng.shuffle(shuffled)
    return shuffled


def create_cell_type_permutation(
    gene_ids,
    cell_types,
    seed
):

    rng = np.random.default_rng(seed)

    shuffled = gene_ids.copy()

    # --------------------------------------------------------
    # 找到所有 cell type
    # --------------------------------------------------------

    unique_cell_types = np.unique(
        cell_types
    )

    # --------------------------------------------------------
    # 每一个 cell type 内部独立 shuffle
    # --------------------------------------------------------

    for cell_type in unique_cell_types:

        indices = np.where(
            cell_types == cell_type
        )[0]

        if len(indices) <= 1:
            continue

        # 只在当前 cell type 内打乱
        values = shuffled[indices].copy()

        rng.shuffle(values)

        shuffled[indices] = values

    return shuffled


def create_permutation(
    gene_ids,
    cell_types,
    seed,
    mode
):

    if mode == "global":

        return create_global_permutation(
            gene_ids,
            seed
        )

    elif mode == "cell_type":

        return create_cell_type_permutation(
            gene_ids,
            cell_types,
            seed
        )

    else:

        raise ValueError(
            f"Unknown permutation mode: {mode}"
        )


# ============================================================
# 7. Tile
#
# 优化前：每个 tile 都对全量点做一次布尔掩码，复杂度 O(N * T)。
# 优化后：先按 (tile_y, tile_x) 排序把同一个 tile 的点排成连续区间，
#         外扩区域只需要拼接相邻 tile 的区间再过滤，复杂度约 O(N)。
# ============================================================

def build_tiles(x, y, tile_size, max_radius):

    if len(x) == 0:
        return []

    tile_x = np.floor(x / tile_size).astype(np.int64)
    tile_y = np.floor(y / tile_size).astype(np.int64)

    order = np.lexsort((tile_x, tile_y))
    sorted_tile_x = tile_x[order]
    sorted_tile_y = tile_y[order]

    change = np.flatnonzero(
        (sorted_tile_x[1:] != sorted_tile_x[:-1])
        | (sorted_tile_y[1:] != sorted_tile_y[:-1])
    ) + 1

    starts = np.concatenate(([0], change))
    ends = np.concatenate((change, [len(order)]))

    # (tx, ty) -> 该 tile 在 order 中的 [start, end)
    slices = {}
    for start, end in zip(starts, ends):
        slices[(int(sorted_tile_x[start]), int(sorted_tile_y[start]))] = (
            int(start), int(end)
        )

    # 外扩矩形最多跨越的 tile 数
    reach = int(np.ceil(max_radius / tile_size)) if tile_size > 0 else 0

    tiles = []
    for (tx, ty), (start, end) in sorted(slices.items()):

        core_x_min = tx * tile_size
        core_x_max = (tx + 1) * tile_size

        core_y_min = ty * tile_size
        core_y_max = (ty + 1) * tile_size

        expanded_x_min = core_x_min - max_radius
        expanded_x_max = core_x_max + max_radius
        expanded_y_min = core_y_min - max_radius
        expanded_y_max = core_y_max + max_radius

        # 排序以保持与原实现一致的升序索引
        core_indices = np.sort(order[start:end])

        parts = []
        for dty in range(-reach, reach + 1):
            for dtx in range(-reach, reach + 1):
                neighbor = slices.get((tx + dtx, ty + dty))
                if neighbor is not None:
                    parts.append(order[neighbor[0]:neighbor[1]])

        candidates = np.concatenate(parts) if parts else core_indices
        candidate_x = x[candidates]
        candidate_y = y[candidates]

        mask = (
            (candidate_x >= expanded_x_min)
            & (candidate_x < expanded_x_max)
            & (candidate_y >= expanded_y_min)
            & (candidate_y < expanded_y_max)
        )

        expanded_indices = np.sort(candidates[mask])

        tiles.append({
            "key": f"{tx}-{ty}",
            "tx": int(tx),
            "ty": int(ty),
            "core_indices": core_indices,
            "expanded_indices": expanded_indices,
        })

    return tiles


# ============================================================
# 8. 单个 tile 的计数
#
# 优化前：逐个 core 点、逐个半径调用 np.unique，Python 循环开销巨大。
# 优化后：整块向量化——
#         1) KDTree 一次性查出 block 内所有 core 点的邻居；
#         2) 用 searchsorted 把每个邻居映射到「首次进入的半径下标」；
#         3) 用 (observe, reference, 半径下标) 组合键做一次 np.unique；
#         4) 沿半径维度 cumsum 得到每个半径的累计计数。
#         结果与原实现完全一致（邻居距离 <= 半径才计入）。
# ============================================================

def _count_block(
    core_x, core_y, core_genes,
    expanded_x, expanded_y, expanded_genes,
    tree, radii, n_radii, n_genes, max_radius
):
    """对一个 block 的 core 点做向量化邻域计数，返回 {(obs, ref): 计数曲线}。"""

    neighbors = tree.query_ball_point(
        np.column_stack([core_x, core_y]),
        r=max_radius
    )

    neighbor_arrays = [
        np.asarray(nb, dtype=np.int64) for nb in neighbors
    ]
    lengths = np.fromiter(
        (array.size for array in neighbor_arrays),
        dtype=np.int64,
        count=len(neighbor_arrays)
    )

    total = int(lengths.sum())
    if total == 0:
        return {}

    flat = (
        np.concatenate(neighbor_arrays)
        if len(neighbor_arrays) > 1
        else neighbor_arrays[0]
    )
    core_rep = np.repeat(
        np.arange(len(core_x), dtype=np.int64),
        lengths
    )

    dx = expanded_x[flat] - core_x[core_rep]
    dy = expanded_y[flat] - core_y[core_rep]
    distances = np.sqrt(dx * dx + dy * dy)

    neighbor_genes = expanded_genes[flat]
    observe_genes = core_genes[core_rep]

    # 只保留 valid genes
    valid = (neighbor_genes >= 0) & (observe_genes >= 0)
    if not valid.any():
        return {}

    neighbor_genes = neighbor_genes[valid]
    observe_genes = observe_genes[valid]
    distances = distances[valid]

    # 每个邻居「首次进入」的半径下标：满足 distance <= radii[i] 的最小 i
    radius_idx = np.searchsorted(radii, distances, side="left")
    inside = radius_idx < n_radii
    if not inside.any():
        return {}

    neighbor_genes = neighbor_genes[inside]
    observe_genes = observe_genes[inside]
    radius_idx = radius_idx[inside]

    combined = (
        observe_genes.astype(np.int64) * n_genes
        + neighbor_genes.astype(np.int64)
    ) * n_radii + radius_idx

    unique_combined, combined_counts = np.unique(combined, return_counts=True)

    pair_id = unique_combined // n_radii
    pair_radius = unique_combined % n_radii

    unique_pairs, pair_inverse = np.unique(pair_id, return_inverse=True)

    # (pair, radius) 组合唯一，可直接赋值；再沿半径 cumsum 得到累计计数
    flat_idx = pair_inverse.astype(np.int64) * n_radii + pair_radius
    matrix = np.zeros(len(unique_pairs) * n_radii, dtype=np.int64)
    matrix[flat_idx] = combined_counts
    matrix = np.cumsum(
        matrix.reshape(len(unique_pairs), n_radii),
        axis=1
    )

    # 只保留目标基因对（target_pair_ids 为 None 时表示全部）
    target_pair_ids = _WORKER_TARGET_PAIR_IDS
    if target_pair_ids is not None:
        keep = np.isin(unique_pairs, target_pair_ids)
        if not keep.any():
            return {}
        unique_pairs = unique_pairs[keep]
        matrix = matrix[keep]

    observe_ids = unique_pairs // n_genes
    reference_ids = unique_pairs % n_genes

    return {
        (int(observe_id), int(reference_id)): matrix[row]
        for row, (observe_id, reference_id) in enumerate(
            zip(observe_ids, reference_ids)
        )
    }


def _filter_by_target(indices, gene_ids, target_mask):
    """只保留 gene 命中目标集合的点；target_mask 为 None 时原样返回。"""

    if target_mask is None:
        return indices

    genes = gene_ids[indices]
    keep = genes >= 0
    if not keep.any():
        return indices[:0]

    safe = np.where(keep, genes, 0)
    keep = keep & target_mask[safe]
    return indices[keep]


def calculate_tile_sparse(tile, use_random):
    if use_random:
        gene_ids = _WORKER_RANDOM_IDS
    else:
        gene_ids = _WORKER_REAL_IDS

    radii = _WORKER_RADII
    n_radii = _WORKER_N_RADII
    n_genes = _WORKER_N_GENES
    max_radius = float(radii[-1])

    target_mask = _WORKER_TARGET_GENE_MASK

    # --------------------------------------------------------
    # 目标基因过滤：只保留参与目标基因对的点。
    # 非目标基因的点既不会成为 observe，也永远不会被计入 reference，
    # 因此提前剔除不影响结果，但能大幅缩小 KDTree 与查询规模。
    # --------------------------------------------------------

    core_indices = _filter_by_target(tile["core_indices"], gene_ids, target_mask)
    if len(core_indices) == 0:
        return tile["key"], {}

    expanded_indices = _filter_by_target(
        tile["expanded_indices"], gene_ids, target_mask
    )
    if len(expanded_indices) == 0:
        return tile["key"], {}

    core_x = _WORKER_X[core_indices]
    core_y = _WORKER_Y[core_indices]

    expanded_x = _WORKER_X[expanded_indices]
    expanded_y = _WORKER_Y[expanded_indices]

    expanded_genes = gene_ids[expanded_indices]
    core_genes = gene_ids[core_indices]

    # --------------------------------------------------------
    # KDTree（几何结构与置换无关，每个 tile 重建一次即可）
    # --------------------------------------------------------
    expanded_points = np.column_stack([expanded_x, expanded_y])
    tree = cKDTree(expanded_points)

    counts = {}
    n_core = len(core_indices)

    for start in range(0, n_core, CORE_BLOCK_SIZE):
        stop = min(start + CORE_BLOCK_SIZE, n_core)
        block_counts = _count_block(
            core_x[start:stop],
            core_y[start:stop],
            core_genes[start:stop],
            expanded_x,
            expanded_y,
            expanded_genes,
            tree,
            radii,
            n_radii,
            n_genes,
            max_radius,
        )
        merge_sparse_counts(counts, block_counts)

    return tile["key"], counts


# ============================================================
# 9. Worker
# ============================================================

def tile_worker(args):
    tile, use_random = args
    return calculate_tile_sparse(tile, use_random)


# ============================================================
# 10. 合并 sparse counts
# ============================================================

def merge_sparse_counts(target, source):
    for key, values in source.items():
        if key not in target:
            target[key] = values.copy()
        else:
            target[key] += values


# ============================================================
# 11. 统计状态（数组存储，便于向量化更新与 checkpoint）
# ============================================================

class PairState:
    """基因对级别的统计状态。

    用数组而不是 dict 存储，理由：

        * 每轮置换的统计更新可以整块向量化（原来每个基因对都要做 4 次
          小数组运算，基因对很多时非常慢）；
        * checkpoint 可以直接 np.savez 落盘，不需要逐 key 序列化。
    """

    def __init__(self, keys, real, null_sum, null_sumsq, extreme, n_done=0):
        self.keys = np.ascontiguousarray(keys, dtype=np.int32)
        self.key_list = [tuple(row) for row in self.keys.tolist()]
        self._row_of = {key: row for row, key in enumerate(self.key_list)}
        self.real = np.ascontiguousarray(real, dtype=np.int64)
        self.null_sum = np.ascontiguousarray(null_sum, dtype=np.float64)
        self.null_sumsq = np.ascontiguousarray(null_sumsq, dtype=np.float64)
        self.extreme = np.ascontiguousarray(extreme, dtype=np.int32)
        self.n_done = int(n_done)

    @classmethod
    def from_counts(cls, real_counts, n_radii, forced_keys=None):
        """由真实计数构建状态。

        forced_keys 不为 None 时（指定了 --pair-file），keys 严格取自该列表，
        顺序与列表一致，真实计数全为 0 的基因对也会保留一行（计数填 0）。
        """

        if forced_keys is not None:
            keys = np.asarray(forced_keys, dtype=np.int32).reshape(-1, 2)
            n_pairs = keys.shape[0]
            real = np.zeros((n_pairs, n_radii), dtype=np.int64)

            for row, key in enumerate(keys.tolist()):
                values = real_counts.get((key[0], key[1]))
                if values is not None:
                    real[row] = values
        else:
            n_pairs = len(real_counts)
            keys = np.empty((n_pairs, 2), dtype=np.int32)
            real = np.empty((n_pairs, n_radii), dtype=np.int64)

            for row, (key, values) in enumerate(real_counts.items()):
                keys[row] = key
                real[row] = values

        return cls(
            keys=keys,
            real=real,
            null_sum=np.zeros((n_pairs, n_radii), dtype=np.float64),
            null_sumsq=np.zeros((n_pairs, n_radii), dtype=np.float64),
            extreme=np.zeros((n_pairs, n_radii), dtype=np.int32),
            n_done=0,
        )

    def update(self, random_counts, n_radii):
        """用一轮置换结果在线更新零分布统计量。"""

        matrix = np.zeros((len(self.key_list), n_radii), dtype=np.float64)

        # 遍历 random_counts（目标基因对模式下很小），而不是全部 key
        row_of = self._row_of
        for key, values in random_counts.items():
            row = row_of.get(key)
            if row is not None:
                matrix[row] = values

        self.null_sum += matrix
        self.null_sumsq += matrix * matrix
        self.extreme += (matrix >= self.real)
        self.n_done += 1


# ============================================================
# 12. 一个 permutation
#
# 注意：
#
# executor 是外部传入的
# 不再在这里创建 ProcessPoolExecutor
# ============================================================

def calculate_global_counts(executor, tiles, use_random):
    global_counts = {}
    tasks = [(tile, use_random) for tile in tiles]
    futures = [executor.submit(tile_worker, task) for task in tasks]

    for future in tqdm(
        as_completed(futures),
        total=len(futures),
        desc=("Random tiles" if use_random else "Real tiles"),
    ):
        tile_key, tile_counts = (future.result())
        merge_sparse_counts(global_counts, tile_counts)

    return global_counts


# ============================================================
# 13. 最终统计
# ============================================================

def compute_pair_statistics(
    real_curve_int,
    null_sum_row,
    null_sumsq_row,
    extreme_row,
    n_perm,
    eps
):
    """单个基因对的统计量（逐行计算，避免一次性展开全部矩阵）。"""

    real_curve = real_curve_int.astype(np.float64)
    mean = null_sum_row / n_perm

    if n_perm > 1:
        variance = (
            null_sumsq_row - (null_sum_row * null_sum_row / n_perm)
        ) / (n_perm - 1)
        variance = np.maximum(variance, 0)
        std = np.sqrt(variance)
    else:
        std = np.zeros_like(mean)

    z = (real_curve - mean) / (std + eps)
    enrichment = (real_curve + eps) / (mean + eps)
    p = (extreme_row + 1) / (n_perm + 1)

    return real_curve, mean, std, z, enrichment, p


# ============================================================
# 14. Effect size
# ============================================================

def calculate_effect_size(
    real_curve,
    null_curve,
    radii
):
    positive_difference = np.maximum(real_curve - null_curve, 0)
    try:
        return np.trapezoid(positive_difference, radii)
    except AttributeError:
        return np.trapz(positive_difference, radii)


# ============================================================
# 15. 最后交点
# ============================================================

def find_last_intersection(
    real_curve,
    null_curve,
    radii
):
    difference = real_curve - null_curve
    intersections = []

    for i in range(len(radii) - 1):
        d1 = difference[i]
        d2 = difference[i + 1]
        if d1 == 0:
            intersections.append(radii[i])

        elif d1 * d2 < 0:
            r1 = radii[i]
            r2 = radii[i + 1]
            r_cross = (r1 + (-d1) * (r2 - r1) / (d2 - d1))
            intersections.append(r_cross)

    if not intersections:
        return np.nan

    return intersections[-1]


# ============================================================
# 16. checkpoint
# ============================================================

def compute_fingerprint(x, y, compact_gene_ids, cell_types, params):
    """数据 + 关键参数的指纹，用来判断 checkpoint 是否仍然有效。"""

    hasher = hashlib.sha1()
    hasher.update(
        json.dumps(params, sort_keys=True, ensure_ascii=False).encode("utf-8")
    )

    for array in (x, y, compact_gene_ids):
        contiguous = np.ascontiguousarray(array)
        hasher.update(str(contiguous.dtype).encode("utf-8"))
        hasher.update(str(contiguous.shape).encode("utf-8"))
        hasher.update(contiguous.view(np.uint8))

    unique_cell_types, inverse = np.unique(cell_types, return_inverse=True)
    hasher.update("\x00".join(map(str, unique_cell_types)).encode("utf-8"))
    hasher.update(
        np.ascontiguousarray(inverse.astype(np.int64)).view(np.uint8)
    )

    return hasher.hexdigest()


def build_checkpoint_meta(fingerprint, n_radii, state):
    return {
        "version": CHECKPOINT_VERSION,
        "fingerprint": fingerprint,
        "n_radii": int(n_radii),
        "n_pairs": int(state.keys.shape[0]),
        "n_done": int(state.n_done),
        "saved_at": time.strftime("%Y-%m-%d %H:%M:%S"),
    }


def save_checkpoint(path, state, meta):
    """原子写入：先写临时文件，再 os.replace，避免中断留下半截文件。"""

    path = Path(path)
    tmp_path = path.with_name(path.name + ".tmp")

    with open(tmp_path, "wb") as f:
        np.savez(
            f,
            keys=state.keys,
            real=state.real,
            null_sum=state.null_sum,
            null_sumsq=state.null_sumsq,
            extreme=state.extreme,
            meta=np.array(json.dumps(meta, ensure_ascii=False)),
        )
        f.flush()
        os.fsync(f.fileno())

    os.replace(tmp_path, path)


def load_checkpoint(path):
    with np.load(path, allow_pickle=False) as data:
        meta = json.loads(str(data["meta"]))
        state = PairState(
            keys=data["keys"],
            real=data["real"],
            null_sum=data["null_sum"],
            null_sumsq=data["null_sumsq"],
            extreme=data["extreme"],
            n_done=meta.get("n_done", 0),
        )
    return meta, state


def try_load_checkpoint(path, fingerprint, n_radii, n_permutations, resume):
    """尝试恢复 checkpoint；不满足条件时返回 None（从头计算）。"""

    if not resume:
        print("[checkpoint] --no-resume：忽略已有 checkpoint，从头计算")
        return None

    if not Path(path).exists():
        return None

    try:
        meta, state = load_checkpoint(path)
    except Exception as exc:
        print(f"[checkpoint] 读取失败（{exc}），从头计算")
        return None

    if meta.get("version") != CHECKPOINT_VERSION:
        print("[checkpoint] 版本不一致，从头计算")
        return None

    if meta.get("fingerprint") != fingerprint:
        print("[checkpoint] 数据或关键参数已变化，忽略旧 checkpoint，从头计算")
        return None

    if int(meta.get("n_radii", -1)) != n_radii:
        print("[checkpoint] 半径设置不一致，从头计算")
        return None

    if state.n_done > n_permutations:
        raise SystemExit(
            f"[checkpoint] 已完成 {state.n_done} 个 permutation，"
            f"大于当前 --n-permutations {n_permutations}；"
            "请调大 --n-permutations 或加 --no-resume"
        )

    if state.n_done >= n_permutations:
        print(
            f"[checkpoint] 命中：{state.n_done} 个 permutation 已全部完成，"
            "跳过计算，直接输出结果"
        )
    else:
        print(
            f"[checkpoint] 命中：已完成 {state.n_done}/{n_permutations} 个 permutation，"
            f"从第 {state.n_done + 1} 个继续"
        )
    return state


# ============================================================
# 17. 优雅中断
# ============================================================

class StopFlag:
    def __init__(self):
        self.stop = False
        self.signals = 0


def install_signal_handlers(flag):
    """第一次收到中断信号：等当前 permutation 完成后保存并退出；第二次：立即退出。"""

    def handler(signum, frame):
        flag.signals += 1
        if flag.signals == 1:
            flag.stop = True
            print(
                "\n[interrupt] 收到中断信号："
                "等当前 permutation 完成后保存 checkpoint 并退出"
                "（再按一次强制退出）"
            )
        else:
            signal.signal(signal.SIGINT, signal.default_int_handler)
            raise KeyboardInterrupt

    for sig in (signal.SIGINT, signal.SIGTERM):
        try:
            signal.signal(sig, handler)
        except (ValueError, AttributeError, OSError):
            pass


# ============================================================
# 18. 主函数
# ============================================================

def main(argv=None):

    args = parse_args(argv)

    radii = np.arange(
        0.0,
        args.max_radius + args.radius_step * 0.5,
        args.radius_step,
        dtype=np.float64
    )
    n_radii = int(radii.size)

    checkpoint_dir = (
        Path(args.checkpoint_dir)
        if args.checkpoint_dir
        else Path(args.output_file).parent
    )
    checkpoint_dir.mkdir(parents=True, exist_ok=True)
    checkpoint_path = checkpoint_dir / (
        f"{Path(args.output_file).stem}.clscore.ckpt.npz"
    )

    stop_flag = StopFlag()
    install_signal_handlers(stop_flag)

    print("SELECT_CELL:", args.select_cell)
    print("Loading transcript data...")

    gene_names, x, y, cell_types = load_transcripts(
        args.input_file,
        args.select_cell
    )

    print(
        f"Total transcripts: "
        f"{len(gene_names):,}"
    )

    print(
        f"Cell types: "
        f"{len(np.unique(cell_types)):,}"
    )

    unique_cell_types, cell_type_counts = np.unique(
        cell_types,
        return_counts=True
    )

    for ct, count in zip(
            unique_cell_types,
            cell_type_counts
    ):
        print(
            f"  {ct}: {count:,}"
        )

    # --------------------------------------------------------
    # gene encoding
    # --------------------------------------------------------

    unique_genes, gene_ids = encode_genes(gene_names)

    n_genes_total = len(unique_genes)

    print(
        f"Total genes: "
        f"{n_genes_total:,}"
    )

    # --------------------------------------------------------
    # 过滤低丰度 gene
    # --------------------------------------------------------

    gene_counts = np.bincount(gene_ids, minlength=n_genes_total)

    valid_gene_mask = (
        gene_counts
        >= args.min_observe_count
    )

    valid_original_ids = np.where(valid_gene_mask)[0]
    valid_genes = unique_genes[valid_original_ids]
    n_valid_genes = len(valid_genes)

    print(
        f"Genes passing minimum count: "
        f"{n_valid_genes:,}"
    )

    # --------------------------------------------------------
    # 将原始 gene ID 映射到 compact ID
    #
    # valid gene:
    #
    #     0
    #     1
    #     2
    #     ...
    #
    # invalid:
    #
    #     -1
    #
    # 这样可以大幅减少矩阵/字典规模
    # --------------------------------------------------------

    old_to_new = np.full(n_genes_total, -1, dtype=np.int32)
    old_to_new[valid_original_ids] = np.arange(n_valid_genes, dtype=np.int32)
    compact_gene_ids = old_to_new[gene_ids]

    # --------------------------------------------------------
    # 目标基因对（--pair-file）
    #
    # 不传 --pair-file 时三者都为 None，行为与原来完全一致（计算全部基因对）。
    # --------------------------------------------------------

    target_gene_mask = None
    target_pair_ids = None
    forced_keys = None
    pair_signature = None

    if args.pair_file:

        requested_pairs = load_pair_file(
            args.pair_file, add_reverse=not args.no_reverse
        )

        gene_to_id = {g: i for i, g in enumerate(valid_genes)}

        missing = sorted({
            g for pair in requested_pairs for g in pair
            if g not in gene_to_id
        })
        if missing:
            raise SystemExit(
                "以下基因不存在于输入数据，或未通过 --min-observe-count "
                f"{args.min_observe_count}：{missing}"
            )

        forced_keys = [
            (gene_to_id[a], gene_to_id[b]) for a, b in requested_pairs
        ]

        target_gene_mask = np.zeros(n_valid_genes, dtype=bool)
        for obs, ref in forced_keys:
            target_gene_mask[obs] = True
            target_gene_mask[ref] = True

        target_pair_ids = np.array(
            sorted(obs * n_valid_genes + ref for obs, ref in forced_keys),
            dtype=np.int64
        )

        pair_signature = sorted(f"{a}\x00{b}" for a, b in requested_pairs)

        print(
            f"Target gene pairs: {len(forced_keys):,} "
            f"(from {args.pair_file}, "
            + ("reverse pairs added automatically)"
               if not args.no_reverse
               else "direction as written, no reverse pairs)")
        )

    # --------------------------------------------------------
    # Tile
    # --------------------------------------------------------

    print(
        "Building spatial tiles..."
    )

    tiles = build_tiles(
        x=x,
        y=y,
        tile_size=args.tile_size,
        max_radius=args.max_radius
    )

    print(
        f"Number of tiles: "
        f"{len(tiles):,}"
    )

    # --------------------------------------------------------
    # checkpoint 指纹与恢复
    # --------------------------------------------------------

    fingerprint_params = {
        "tile_size": args.tile_size,
        "max_radius": args.max_radius,
        "radius_step": args.radius_step,
        "n_radii": n_radii,
        "permutation_mode": args.permutation_mode,
        "min_observe_count": args.min_observe_count,
        "random_seed": args.random_seed,
        "select_cell": sorted(args.select_cell) if args.select_cell else None,
        "target_pairs": pair_signature,
    }

    fingerprint = compute_fingerprint(
        x, y, compact_gene_ids, cell_types, fingerprint_params
    )

    state = try_load_checkpoint(
        checkpoint_path,
        fingerprint,
        n_radii,
        args.n_permutations,
        args.resume
    )

    need_workers = state is None or state.n_done < args.n_permutations

    shm_handles = []
    executor = None
    random_shape = None
    random_dtype = None
    random_shm = None

    try:

        # ====================================================
        # SharedMemory + ProcessPool
        #
        # 关键：只创建一次，所有 permutation 复用
        # ====================================================

        if need_workers:

            n_workers = min(args.n_workers, len(tiles))
            n_workers = max(1, n_workers)
            print(f"Using {n_workers} worker processes")

            print("Creating shared memory...")

            x_shm, x_shape, x_dtype = create_shared_array(x)
            y_shm, y_shape, y_dtype = create_shared_array(y)
            real_shm, real_shape, real_dtype = create_shared_array(compact_gene_ids)

            # random labels
            random_gene_ids = compact_gene_ids.copy()
            random_shm, random_shape, random_dtype = create_shared_array(
                random_gene_ids
            )

            shm_handles = [x_shm, y_shm, real_shm, random_shm]

            executor = ProcessPoolExecutor(
                max_workers=n_workers,
                initializer=init_worker,
                initargs=(
                    x_shm.name,
                    x_shape,
                    x_dtype,
                    y_shm.name,
                    y_shape,
                    y_dtype,
                    real_shm.name,
                    real_shape,
                    real_dtype,
                    random_shm.name,
                    random_shape,
                    random_dtype,
                    radii,
                    n_valid_genes,
                    target_gene_mask,
                    target_pair_ids,
                )
            )
        else:
            print("All permutations already done in checkpoint, skip computation.")

        # ====================================================
        # 真实数据
        # ====================================================

        if state is None:

            print(
                "\nCalculating real counts..."
            )
            real_counts = calculate_global_counts(
                executor=executor,
                tiles=tiles,
                use_random=False
            )

            print(
                f"Observed gene pairs: "
                f"{len(real_counts):,}"
            )

            if len(real_counts) == 0 and forced_keys is None:
                raise RuntimeError("没有观察到任何 gene pair。")

            state = PairState.from_counts(
                real_counts, n_radii, forced_keys=forced_keys
            )
            del real_counts

            save_checkpoint(
                checkpoint_path,
                state,
                build_checkpoint_meta(fingerprint, n_radii, state)
            )
            print(f"[checkpoint] 真实计数已保存：{checkpoint_path}")

        # ====================================================
        # permutations
        # ====================================================

        print(
            f"\nPermutation mode: "
            f"{args.permutation_mode}"
        )

        print(
            f"Running "
            f"{args.n_permutations} "
            f"permutations..."
        )

        shared_random = None
        if executor is not None:
            shared_random = np.ndarray(
                random_shape,
                dtype=np.dtype(random_dtype),
                buffer=random_shm.buf
            )

        for permutation_idx in range(state.n_done, args.n_permutations):

            print(
                f"\nPermutation "
                f"{permutation_idx + 1}/"
                f"{args.n_permutations}"
            )

            shuffled = create_permutation(
                gene_ids=compact_gene_ids,
                cell_types=cell_types,
                seed=args.random_seed + permutation_idx,
                mode=args.permutation_mode
            )
            shared_random[:] = shuffled

            # ------------------------------------------------
            # 计算 random counts
            # ------------------------------------------------
            random_counts = calculate_global_counts(
                executor=executor,
                tiles=tiles,
                use_random=True
            )

            # ------------------------------------------------
            # 在线更新统计量
            # ------------------------------------------------
            state.update(random_counts, n_radii)

            # ------------------------------------------------
            # 删除本轮 dictionary
            # ------------------------------------------------

            del random_counts
            del shuffled

            # ------------------------------------------------
            # checkpoint
            # ------------------------------------------------

            if (
                state.n_done % max(1, args.checkpoint_every) == 0
                or stop_flag.stop
                or state.n_done == args.n_permutations
            ):
                save_checkpoint(
                    checkpoint_path,
                    state,
                    build_checkpoint_meta(fingerprint, n_radii, state)
                )

            if stop_flag.stop:
                print(
                    f"\n[interrupt] 已在第 {state.n_done} 个 permutation 后保存 checkpoint："
                    f"{checkpoint_path}"
                )
                print("[interrupt] 重新运行同样的命令即可继续计算。")
                raise SystemExit(130)

    finally:
        # ========================================================
        # 非常重要：
        # 先关闭 executor
        # 再释放 SharedMemory
        # ========================================================
        if executor is not None:

            print(
                "Shutting down workers..."
            )

            executor.shutdown(
                wait=True,
                cancel_futures=True
            )

        # --------------------------------------------------------
        # SharedMemory cleanup
        # --------------------------------------------------------

        for shm in shm_handles:

            try:
                shm.close()
            except Exception:
                pass

            try:
                shm.unlink()
            except FileNotFoundError:
                pass

            except Exception:
                pass

        if shm_handles:
            print(
                "Shared memory released."
            )

    # ========================================================
    # 最终统计
    # ========================================================

    print(
        "\nCalculating final statistics..."
    )

    n_perm = state.n_done

    # ========================================================
    # 输出（原子写入）
    # ========================================================

    print("Writing results...")
    output_path = Path(args.output_file)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_output_path = output_path.with_name(output_path.name + ".tmp")

    with open(tmp_output_path, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow([
            "observe_gene",
            "reference_gene",
            "p_value",
            "min_p_value",
            "effect_area",
            "last_intersection",
            "max_enrichment",
            "max_z_score",
            "max_enrichment_radius",
            "max_z_radius"
        ])

        # 指定了 --pair-file 时输出全部请求的基因对（真实计数为 0 也保留），
        # 否则沿用原行为：跳过真实计数全为 0 的基因对。
        output_all = forced_keys is not None

        for row in tqdm(
            range(state.keys.shape[0]),
            desc="Writing gene pairs"
        ):
            real_curve_int = state.real[row]

            if not output_all and not real_curve_int.any():
                continue

            (
                real_curve,
                null_curve,
                _std_curve,
                z_curve,
                enrichment_curve,
                p_curve
            ) = compute_pair_statistics(
                real_curve_int,
                state.null_sum[row],
                state.null_sumsq[row],
                state.extreme[row],
                n_perm,
                args.eps
            )

            effect_area = calculate_effect_size(real_curve, null_curve, radii)
            last_intersection = find_last_intersection(
                real_curve, null_curve, radii
            )

            # ------------------------------------------------
            # max enrichment
            # ------------------------------------------------
            max_enrichment_idx = int(np.argmax(enrichment_curve))
            max_enrichment = enrichment_curve[max_enrichment_idx]
            max_enrichment_radius = radii[max_enrichment_idx]

            # ------------------------------------------------
            # max Z
            # ------------------------------------------------
            max_z_idx = int(np.argmax(z_curve))
            max_z = z_curve[max_z_idx]
            max_z_radius = radii[max_z_idx]

            # ------------------------------------------------
            # p
            # ------------------------------------------------
            min_p = np.min(p_curve)
            p_at_max_z = p_curve[max_z_idx]

            observe_id = int(state.keys[row, 0])
            reference_id = int(state.keys[row, 1])

            writer.writerow([
                valid_genes[observe_id],
                valid_genes[reference_id],
                p_at_max_z,
                min_p,
                effect_area,
                (
                    "None"
                    if np.isnan(
                        last_intersection
                    )
                    else last_intersection
                ),
                max_enrichment,
                max_z,
                max_enrichment_radius,
                max_z_radius
            ])

    os.replace(tmp_output_path, output_path)

    print(
        "\nFinished:"
        f" {args.output_file}"
    )

    if args.clear_checkpoint:
        try:
            checkpoint_path.unlink()
            print("Checkpoint removed.")
        except FileNotFoundError:
            pass
    else:
        print(f"Checkpoint kept: {checkpoint_path}")


if __name__ == "__main__":
    main()
