.. Modified in the ziczhang/MPRAflow maintenance fork.

.. _faq:

==========================
Frequently Asked Questions
==========================

If you have more question please write us a ticket on `github <https://github.com/shendurelab/MPRAflow/issues>`_.

MPRAflow cannot find a dependency
    Follow :ref:`Installation` and make the MPRAflow environment available on both the submit and compute nodes. The workflow launches the Python interpreter and command-line tools from PATH.

Can I use STARR-seq with MPRAflow?
    No. For more details have a look at this `comment <https://github.com/shendurelab/MPRAflow/issues/27#issuecomment-636515565>`_.


The pipeline is giving an error **"QXcbConnection: Could not connect to display"** and won't run. How can I fix this?
    Depending on your cluser configuration, the QT_QPA_PLATFORM variable may not be compatible with the plotting scripts in the pipeline. To resolve this error, add **QT_QPA_PLATFORM='offscreen'** to your **.bash_profile**.
