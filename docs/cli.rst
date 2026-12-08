Command-line Tools
==================

Stage 1 of the workflow (detection of colocalized gene pairs) is performed by a
standalone command-line program. It does not depend on the ``RNAcola`` package
itself, but requires basic dependencies such as ``numpy``, ``scipy``, and
``tqdm`` for the Python implementation.

Two implementations are available. They accept **identical parameters** and
produce **identical output**:

* **C implementation (recommended)** — precompiled binaries in
  ``release/``. Substantially faster.
* **Python implementation** — ``script/cal_clscore.py``. Useful if you need to
  modify the algorithm.

Precompiled binaries
--------------------

.. list-table::
   :header-rows: 1
   :widths: 40 20 40

   * - File
     - Platform
     - Linking
   * - ``clscore-x86_64-unknown-linux-musl``
     - Linux x86-64
     - Static; runs on any distribution, including Alpine. Recommended for distribution.
   * - ``clscore-x86_64-unknown-linux-gnu``
     - Linux x86-64
     - Dynamic; requires glibc.
   * - ``clscore.exe``
     - Windows x86-64
     - —

If no precompiled binary fits your platform, build from
``release/clscore.c``, which has no third-party dependencies:

.. code-block:: bash

   # Linux
   gcc -O3 -std=c11 -ffp-contract=off -pthread clscore.c -o clscore -lm

   # Windows (MinGW)
   gcc -O3 -std=c11 -ffp-contract=off clscore.c -o clscore.exe -lm

.. warning::

   Keep ``-ffp-contract=off`` and do **not** enable ``-ffast-math``. Otherwise
   the last digits of floating-point results may differ from the reference
   output.

``cal_clscore``
---------------

Runs a permutation test on gene pairs in the input transcript table and outputs
colocation statistics. The input is a CSV file with at least six columns: gene
name, x, y, z, an unused column, and cell type.

All gene pairs:

.. code-block:: bash

   clscore-x86_64-unknown-linux-musl \
     -i transcripts_with_celltype.all_samples.csv \
     -o ./pair.result.tsv

A specific list of gene pairs — only these pairs are computed, which is much
faster when you already know which pairs you care about. Every listed pair is
written to the output, even when its observed count is zero:

.. code-block:: bash

   clscore-x86_64-unknown-linux-musl \
     -i transcripts_with_celltype.all_samples.csv \
     -o ./pair.result.tsv \
     --pair-file pair-file.csv

Restricting the analysis to specific cell types:

.. code-block:: bash

   clscore-x86_64-unknown-linux-musl \
     -i transcripts_with_celltype.all_samples.csv \
     -o ./pair.result.tsv \
     --select-cell Gra Basal-1 Basal-2 Spi-1 Spi-2 \
     --permutation-mode cell_type

To use the Python implementation instead, replace the binary name with
``python script/cal_clscore.py``; all parameters are the same.

Parameters
~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 26 16 58

   * - Parameter
     - Default
     - Description
   * - ``-i`` / ``--input``
     - required
     - Input CSV file (transcripts / genes / cells)
   * - ``-o`` / ``--output``
     - required
     - Output TSV path
   * - ``--tile-size``
     - ``100``
     - Tile size for spatial partitioning
   * - ``--max-radius``
     - ``2.0``
     - Maximum radius for the colocation analysis
   * - ``--radius-step``
     - ``0.2``
     - Step between consecutive radii
   * - ``--n-permutations``
     - ``100``
     - Number of permutations
   * - ``--permutation-mode``
     - ``cell_type``
     - Permutation mode: ``global`` or ``cell_type``
   * - ``--n-workers``
     - ``5``
     - Number of parallel workers
   * - ``--min-observe-count``
     - ``5``
     - Minimum transcript count for a gene
   * - ``--eps``
     - ``1e-12``
     - Numerical epsilon
   * - ``--random-seed``
     - ``42``
     - Random seed
   * - ``--select-cell``
     - none
     - Cell types to include; accepts multiple values. If omitted, all cell types are used.
   * - ``--pair-file``
     - none
     - CSV with two columns (``observe_gene``, ``reference_gene``). Only these pairs are computed, and the reverse pair is added automatically. If omitted, all gene pairs are computed.
   * - ``--no-reverse``
     - off
     - With ``--pair-file``: do not add the reverse pair, compute only the direction written in the file. ``(A,B)`` and ``(B,A)`` give identical numbers, so this avoids duplicated rows.
   * - ``--checkpoint-dir``
     - directory of ``--output``
     - Directory for checkpoint files
   * - ``--checkpoint-every``
     - ``1``
     - Write a checkpoint every N permutations
   * - ``--no-resume``
     - off
     - Ignore an existing checkpoint and start from scratch
   * - ``--clear-checkpoint``
     - off
     - Delete the checkpoint file after the result is written successfully

Interrupting and resuming
~~~~~~~~~~~~~~~~~~~~~~~~~

Both implementations write a checkpoint after every permutation. If a run is
interrupted, rerun the same command and it resumes where it stopped; you can
also raise ``--n-permutations`` to extend a finished run. A checkpoint is
discarded automatically when the input data or the analysis parameters change.

Output columns
~~~~~~~~~~~~~~

The columns of the output table, which can be passed directly to
``RNAcola.read_clscore()``:

.. list-table::
   :header-rows: 1
   :widths: 10 28 62

   * - Column
     - Field
     - Meaning
   * - 1
     - ``observe_gene``
     - Observed gene
   * - 2
     - ``reference_gene``
     - Reference gene
   * - 3
     - ``p_value``
     - Colocation test p-value
   * - 4
     - ``min_p_value``
     - Minimum p-value across radii
   * - 5
     - ``effect_area``
     - Effect area
   * - 6
     - ``last_intersection``
     - Radius at which the observed curve last crosses the null expectation
   * - 7
     - ``max_enrichment``
     - Maximum enrichment
   * - 8
     - ``max_z_score``
     - Maximum Z-score
   * - 9
     - ``max_enrichment_radius``
     - Radius at which enrichment is maximal
   * - 10
     - ``max_z_radius``
     - Radius at which the Z-score is maximal

``cal_clscore_gene_pair.py``
----------------------------

An alternative script that runs a permutation test on a specified set of gene
pairs and additionally writes curves and plots for each pair. It uses its own
parameter set:

.. code-block:: bash

   python script/cal_clscore_gene_pair.py \
     --input transcripts.csv \
     --output gene_pairs.tsv \
     --target-pairs ARL10:MALAT1 EGFR:CDKN1A \
     --select-cells Gra Basal-1

Parameters:

.. list-table::
   :header-rows: 1
   :widths: 26 16 58

   * - Parameter
     - Default
     - Description
   * - ``--input``
     - required
     - Input CSV (``gene,x,y,...``)
   * - ``--output``
     - required
     - Output TSV path
   * - ``--target-pairs``
     - required
     - Target gene pairs in ``GENE_A:GENE_B`` format; multiple pairs are allowed
   * - ``--plot-dir``
     - ``plots/`` next to the output
     - Directory for plots and curve CSV files
   * - ``--tmp-dir``
     - ``tmp/`` next to the output
     - Temporary directory
   * - ``--tile-size``
     - ``1000.0``
     - Tile size for spatial partitioning
   * - ``--max-radius``
     - ``5.0``
     - Maximum radius
   * - ``--radius-step``
     - ``0.1``
     - Radius step
   * - ``--n-permutations``
     - ``100``
     - Number of permutations
   * - ``--n-workers``
     - ``32``
     - Number of parallel workers
   * - ``--min-count``
     - ``5``
     - Minimum transcript count for a gene
   * - ``--seed``
     - ``42``
     - Random seed
   * - ``--select-cells``
     - none
     - Cell types to keep (column 6 of the input); accepts multiple values
   * - ``--no-plot``
     - off
     - Skip plotting

.. note::

   To restrict the main ``cal_clscore`` program to a list of gene pairs, use
   ``--pair-file`` rather than this script; the C implementation is faster and
   does not produce per-pair plots.
