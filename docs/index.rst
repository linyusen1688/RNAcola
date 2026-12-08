RNAcola Documentation
=====================

**RNAcola** is a Python toolkit for RNA colocation analysis in spatial
transcriptomics. The framework has two stages: command-line scripts under
``script/`` use permutation testing to find colocalized gene pairs; the core
object :class:`rnacola.rnacola.RNAcola` (which inherits from ``SpatialData``)
then reads the scores, builds a colocation network, partitions it into gene
communities with the Leiden algorithm, and performs GO functional enrichment,
subcellular-region enrichment, and visualization.

This website is generated with `Sphinx <https://www.sphinx-doc.org/>`_. The API
documentation is extracted directly from source docstrings, and the tutorial
pages are converted from the project's Jupyter Notebooks.

.. toctree::
   :maxdepth: 2
   :caption: Getting started

   overview
   quickstart

.. toctree::
   :maxdepth: 2
   :caption: Tutorials

   tutorials/index

.. toctree::
   :maxdepth: 2
   :caption: Reference

   cli
   api

Indices and tables
------------------

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
