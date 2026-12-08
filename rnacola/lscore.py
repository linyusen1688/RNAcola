import spatialdata_plot  # noqa: F401
import os
import pandas as pd
from spatialdata import SpatialData
import spatialdata_plot  # noqa: F401
from scipy.spatial import cKDTree
import random
from concurrent.futures import ProcessPoolExecutor, as_completed
from scipy.stats import ttest_rel
import numpy as np
from tqdm import tqdm
import networkx as nx
import random
from scipy.spatial import cKDTree
from shapely.geometry import LineString
from minisom import MiniSom
from collections import defaultdict
import numpy as np
from sklearn.decomposition import TruncatedSVD




def compute_cell_center(
    subset,
    gene_col="feature_name",
    x_col="x",
    y_col="y",
):
    """Computes the geometric center (centroid) of a single cell.

    Collects the coordinates of all transcripts in the subset and takes the
    arithmetic mean of x and y separately as the cell center.

    Args:
        subset: Transcript data for a single cell (pandas or Dask
            DataFrame). Must contain the columns ``feature_name``, ``x``,
            and ``y``.

    Returns:
        A list ``[x, y]`` of length 2 representing the cell centroid.
    """

    points_list = []

    for gene, x, y in zip(
        subset[gene_col],
        subset[x_col],
        subset[y_col],
    ):
        points_list.append([x, y])

    points_list = np.array(points_list)

    x = np.mean(points_list[:, 0])
    y = np.mean(points_list[:, 1])

    return [x, y]


def compute_gene_distance(
    subset,
    center: list,
    gene_col="feature_name",
    x_col="x",
    y_col="y",
):
    """Computes Euclidean distances from each gene's transcripts to the cell center.

    Groups transcript coordinates by gene name first, then computes the
    distance from every transcript of each gene to the given center point.

    Args:
        subset: Transcript data for a single cell. Must contain the columns
            ``feature_name``, ``x``, and ``y``.
        center: A length-2 cell center coordinate ``[x, y]``, typically
            produced by :func:`compute_cell_center`.

    Returns:
        A dict ``gene_name -> np.ndarray`` mapping each gene to an array of
        Euclidean distances from its transcripts to the cell center.
    """

    GeneLocation = {}

    for gene, x, y in zip(
        subset[gene_col],
        subset[x_col],
        subset[y_col],
    ):
        if gene not in GeneLocation:
            GeneLocation[gene] = []

        GeneLocation[gene].append([x, y])

    GeneDistance = {}

    for gene in GeneLocation:
        cell_array = []
        gene_array = []

        for x, y in GeneLocation[gene]:
            cell_array.append(center)
            gene_array.append([x, y])

        cell_array = np.array(cell_array)
        gene_array = np.array(gene_array)

        distances = np.linalg.norm(
            cell_array - gene_array,
            axis=1,
        )

        GeneDistance[gene] = distances

    return GeneDistance


def sigmoid(x):
    """Sigmoid activation mapping any real value into the interval (0, 1).

    Args:
        x: Scalar or NumPy array input.

    Returns:
        Sigmoid output with the same shape as the input, in range (0, 1).
    """
    return 1 / (1 + np.exp(-x))


def compute_gene_lscore(data,mean,std):
    """Computes a gene localization score from the standardized mean distance.

   Averages the input distance array, standardizes the average using the
   provided global mean and standard deviation (z-score), and finally maps
   the result through a sigmoid into (0, 1).

   Args:
       data: Distance array of transcripts for a single gene.
       mean: Global mean of the reference distribution (typically the mean
           distance over all transcripts in the cell).
       std: Global standard deviation of the reference distribution.

   Returns:
       The localization score of the gene, in range (0, 1).
   """

    avg = np.average(data)
    p2 = (avg-mean)/std
    p2 = sigmoid(p2)
    return p2


def process_one_cell(
    cell_id,
    subset,
    gene_col="feature_name",
    x_col="x",
    y_col="y",
):
    """Processes a single cell and computes localization scores for its genes.

    Workflow: return an empty dict for an empty subset; otherwise compute the
    cell centroid and per-gene transcript distances to the centroid, use the
    mean/std of all distances as the reference distribution, and compute a
    localization score for each gene.

    Args:
        cell_id: ID of the current cell, returned unchanged with the result.
        subset: Transcript data for this cell (pandas or Dask DataFrame).
            Must contain the columns ``feature_name``, ``x``, and ``y``.

    Returns:
        A tuple ``(cell_id, gene_lscore)``, where ``gene_lscore`` is a dict
        ``gene_name -> score``. Empty dict when there is no valid data.
    """

    try:
        if subset.shape[0].compute() == 0:
            return cell_id, {}
    except AttributeError:
        if subset.shape[0] == 0:
            return cell_id, {}

    CellCenter = compute_cell_center(
        subset,
        gene_col=gene_col,
        x_col=x_col,
        y_col=y_col,
    )

    gene_distance = compute_gene_distance(
        subset,
        CellCenter,
        gene_col=gene_col,
        x_col=x_col,
        y_col=y_col,
    )

    mean_list = [gene_distance[g] for g in gene_distance]

    if len(mean_list) == 0:
        return cell_id, {}

    mean_list = np.concatenate(mean_list)

    mean = np.average(mean_list)
    std = np.std(mean_list)

    gene_lscore_cell = {}

    for gene in gene_distance:
        p = compute_gene_lscore(
            gene_distance[gene],
            mean,
            std,
        )
        gene_lscore_cell[gene] = p

    return cell_id, gene_lscore_cell



def compute_gene_location(
    cell_points,
    cell_ids: list | str,
    cell_col="cell_id",
    gene_col="feature_name",
    x_col="x",
    y_col="y",
    max_workers=32,
):
    """Computes gene localization scores for multiple cells in parallel.

    Filters transcript subsets per ``cell_id``, then calls
    :func:`process_one_cell` in parallel via a process pool and aggregates
    the gene scores across all cells.

    Args:
        cell_points: Transcript data for all cells. Must contain the columns
            ``cell_id``, ``feature_name``, ``x``, and ``y``, and support
            boolean indexing by ``cell_id`` plus ``.compute()`` (Dask
            DataFrame).
        cell_ids: A single cell ID or a list of cell IDs.

    Returns:
        A dict ``cell_id -> {gene_name: score}`` mapping each cell to the
        localization scores of its genes.
    """

    if isinstance(cell_ids, str):
        cell_ids = [cell_ids]

    gene_lscore = {}

    cell_groups = [
        (
            cell_id,
            cell_points[cell_points[cell_col] == cell_id].compute(),
        )
        for cell_id in cell_ids
    ]

    with ProcessPoolExecutor(max_workers=max_workers) as executor:

        futures = {
            executor.submit(
                process_one_cell,
                cid,
                subset,
                gene_col,
                x_col,
                y_col,
            ): cid
            for cid, subset in cell_groups
        }

        for fut in tqdm(
                as_completed(futures),
                total=len(futures),
        ):
            cell_id, gene_score = fut.result()
            gene_lscore[cell_id] = gene_score

    return gene_lscore


