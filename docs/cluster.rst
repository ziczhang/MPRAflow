===============================
Running MPRAflow on HPC Cluster
===============================

Nextflow gives us the opportunity to run MPRAflow in a cluster environment. Right now we split up processes into two main groups: `longtime` and `shorttime`. We can define different job setting for both groups. As you can imagine from the names `longtime` defines processes that takes a while when running. Sometimes several days. `shortime` defines processes that are quicker and are usually done in several minutes.

The default executor runs locally. To submit processes to SGE, LSF or SLURM, open ``conf/cluster.config`` and remove the leading ``//`` from the configuration lines in the chosen executor block. Adjust its queue and resource requests for your cluster. The compute nodes must have access to the shared MPRAflow environment. Supply a work directory visible at the same path on the launcher and all compute nodes, for example ``-w /shared/path/work``. Local runs default to a private directory in ``/tmp``. An explicitly selected work directory is retained after the run.

  .. note:: Please consult your cluster's wiki page for cluster specific commands and change clusterOptions = to reflect these specifications. Additionally, for large libraries, more memory can be specified in this location.
