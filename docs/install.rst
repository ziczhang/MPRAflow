.. Modified in the ziczhang/MPRAflow maintenance fork.

.. _Installation:

=====================
Installation
=====================

Linux workflow environment
==========================

Run these commands in the MPRAflow checkout. The same Conda environment supplies
Nextflow 26.10.7, Java 21, Python 3.12 and the tools for all four DSL2 workflows.

.. code-block:: bash

    conda env create -f environment.yml
    conda run -n MPRAflow nextflow run association.nf --help
    conda run -n MPRAflow nextflow run count.nf --help
    conda run -n MPRAflow python -m unittest discover -s tests -v

Cluster compute nodes must be able to access the environment and inherit its
PATH. The default executor runs on the local machine.
