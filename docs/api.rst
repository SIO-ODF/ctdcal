.. API reference page, created 9/20/21 (inspired by seaborn)
.. Reorganized 2026-12 for the processors/parsers/fitting package layout.
.. Subpackages without an __init__.py (e.g. flagging, plotting) are namespace
.. packages, so their modules are listed explicitly rather than recursively.

.. currentmodule:: ctdcal

API reference
=============

Common utilities
----------------

.. autosummary::
   :toctree: generated/
   :template: custom-module-template.rst

   common

Parsers
-------
Readers for instrument configuration and reference data files.

.. autosummary::
   :toctree: generated/
   :template: custom-module-template.rst

   parsers.parse_ctd_xmlcon
   parsers.parse_rbr_duet_pt
   parsers.parse_sbe35

Processors
----------
Conversion of raw instrument data and processing of CTD and bottle data.

.. autosummary::
   :toctree: generated/
   :template: custom-module-template.rst

   processors.sbe_reader
   processors.cast_tools
   processors.functions_ctd
   processors.functions_aux
   processors.functions_oxy
   processors.functions_salt
   processors.proc_bottle
   processors.proc_oxy_ctd
   processors.proc_oxy_odf
   processors.proc_reft
   processors.proc_reft_rbr
   processors.proc_salt_odf
   processors.convert_legacy

Fitting
-------
Calibration of CTD sensors against bottle and reference data.

.. autosummary::
   :toctree: generated/
   :template: custom-module-template.rst

   fitting.fit_common
   fitting.fit_ctd
   fitting.fit_oxy
   fitting.fit_oxy_rinko
   fitting.fit_legacy

Flagging
--------

.. autosummary::
   :toctree: generated/
   :template: custom-module-template.rst

   flagging.flag_common

Plotting
--------

.. autosummary::
   :toctree: generated/
   :template: custom-module-template.rst

   plotting.plot_ctd
   plotting.plot_fit

Output formats and reporting
----------------------------

.. autosummary::
   :toctree: generated/
   :template: custom-module-template.rst

   formats.exchange
   reporting.report_odf

Legacy modules
--------------
Modules from before the package reorganization. They are kept for existing
processing scripts and are being replaced by the subpackages above.

.. autosummary::
   :toctree: generated/
   :template: custom-module-template.rst

   config
   convert
   ctd_plots
   io
   odf_io
   oxy_fitting
   process_bottle
   process_ctd
   rinko
