.. differential_inclusion_analysis


===============================
Differential inclusion analysis
===============================

This downstream module tests for differential inclusion of annotated and novel microexons between user-defined groups of samples. By default it uses MicroExonator's own counts and needs no extra software (see *Without Whippet* below). With ``delta_method : whippet`` it uses `Whippet <https://github.com/timbitz/Whippet.jl>`_ instead, which also tests other splicing events. Whippet builds a contiguous splice graph for each gene from the annotation, where nodes are non-overlapping stretches of exonic sequence and edges are splice junctions or contiguous sequence, and quantifies splicing by mapping reads directly to these graphs. MicroExonator adds the detected microexons to the annotation first, so that they become nodes of the graph.

Whippet's k-mers are long relative to microexons, so its own PSI for microexon nodes is not reliable. For microexons, use the ``.diff.ME.microexons`` results described below, which are computed from MicroExonator's PSI.

Without Whippet
===============

By default (``delta_method : microexonator``), MicroExonator tests differential inclusion of microexons itself, and neither Julia nor Whippet is needed; set ``delta_method : whippet`` for the Whippet route described in the rest of this page. It applies Whippet's statistical model (``whippet-delta.jl``) to MicroExonator's own per-sample PSI and read counts:

* each sample with a PSI and at least ``delta_min_reads`` reads gives the posterior Beta(PSI × N + 1, (1 − PSI) × N + 1), where N is the sample's corrected inclusion plus exclusion reads;
* the posteriors of a group's replicates are sampled, pooled and fitted with a single Beta;
* ``DeltaPsi`` is the difference between the group means, and ``Probability`` is the probability that the difference is not in the opposite direction, estimated from ``delta_empirical_size`` draws.

Only ``whippet_delta`` (the comparisons YAML file, described below) is required; ``whippet_bin_folder`` and ``julia`` can be left out. Results are written to ``Delta/{comparison_ID}.diff.ME.microexons``, with the same columns as the Whippet route plus the number of samples and reads used in each group. Whippet-specific columns (``Node``, ``Complexity``, ``Entropy``) are ``NA``.

.. _delta_microexons:

Which microexons are tested
---------------------------

``delta_microexons`` sets which microexons are tested:

* ``robust`` (default) tests the microexons that pass the confidence filter. With the default filter, a microexon needs both of these in at least one condition: a PSI whose 95% confidence interval starts at 0.1 or higher in more than half of the samples where it could be measured, and at least 3 reads in total that span the whole microexon. Microexons that are mostly skipped in every condition are therefore not tested. It is the better choice when MicroExonator searches for new microexons, because it leaves out weak candidates.
* ``all`` tests every microexon with enough reads (``delta_min_reads``). It is useful when only known microexons are measured (``skip_discovery : T`` and ``only_db : T``), or to test the same list of microexons in every data set. With discovery on, the results also include unfiltered new candidates, so interpret those with care.

Both settings give the same ``DeltaPsi`` and ``Probability`` for a microexon they both test. The setting does not change how reads are counted.

Differences from the Whippet route
----------------------------------

Compared with the Whippet route, a microexon is only tested with samples where MicroExonator measured it. The Whippet route keeps Whippet's own PSI for samples without a MicroExonator PSI, and weighs every sample by Whippet's read count for the node.

Install
=======

Whippet runs on Julia. The current Whippet release works with Julia 1.6, which can be built from its repository:

.. code-block:: bash

    git clone https://github.com/JuliaLang/julia
    cd julia
    git checkout v1.6.0
    make

This produces a ``julia`` executable inside the ``julia/`` folder (prebuilt binaries from `julialang.org <https://julialang.org/downloads/oldreleases/>`_ work too). Then install Whippet with that Julia:

.. code-block:: bash

    git clone https://github.com/timbitz/Whippet.jl.git
    cd Whippet.jl
    /path/to/julia --project -e 'using Pkg; Pkg.instantiate()'

where ``/path/to/julia`` is the full path of the Julia executable.

Configure
=========

Add these keys to ``config.yaml``:

.. code-block:: yaml

    whippet_bin_folder : /path/to/Whippet.jl/bin
    julia : /path/to/julia/julia
    Gene_anontation_GTF : /path/to/gencode.annotation.gtf
    whippet_delta : /path/to/whippet_delta.yaml

* ``whippet_bin_folder``: the ``bin/`` folder of the Whippet installation.
* ``julia``: the Julia executable used to install Whippet.
* ``Gene_anontation_GTF``: the gene annotation as `GTF <https://en.wikipedia.org/wiki/Gene_transfer_format>`_, with gene, transcript and exon features. Use the same annotation as for discovery and quantification.
* ``whippet_delta``: a YAML file describing the comparisons (see below).

MicroExonator passes its corrected PSI values to Whippet by default. Set ``use_uncorrected_PSI : T`` only to reproduce analyses that used the uncorrected values; it affects the ``.diff.ME.microexons`` results, not the PSI values Whippet calculates itself.

whippet_delta YAML file
-----------------------

Each comparison has this structure:

.. code-block:: bash

    comparison_ID:
      A : sample1,sample2,sample3
      B : sample4,sample5,sample6

where ``sample1`` to ``sample6`` are sample names as defined in the input files (see :doc:`setup`; for SRA data, the run accessions) and ``comparison_ID`` is any name for the comparison. There is no limit on the number of comparisons or on group sizes. The :download:`YAML file <../../Examples/Runs/Parada_et_al/whippet_delta.yaml>` used in our publication is an example.

.. warning::

    Inside this YAML file sample groups must be named ``A`` and ``B``.


Optional parameters
-------------------

To skip discovery and quantification and analyse only the splicing events in the GTF annotation, add:

.. code-block:: bash

    downstream_only : T

Whippet then builds its index from ``Gene_anontation_GTF`` alone and tests every comparison with ``whippet-delta``; ``Only_whippet`` and ``delta_method : whippet`` are implied. The MicroExonator test needs quantification, so ``delta_method : microexonator`` together with ``downstream_only`` stops at start-up.

Extra options for ``whippet-quant`` can be given as one string with ``whippet_flags``, for example ``whippet_flags : "--biascorrect"``.

Run
===

Run the usual MicroExonator command with ``differential_inclusion`` as the target. If discovery and quantification have not been run yet, they are added to the job plan and their results are passed to the differential test automatically (unless ``downstream_only`` is ``T``). A single command can therefore run thousands of jobs; a dry-run (``-n``) first is recommended.

.. code-block:: bash

    snakemake -s MicroExonator.smk  --cluster-config cluster.json --cluster {cluster system params} --use-conda -k  -j {number of parallel jobs} differential_inclusion



Output
======

Results are in the ``Whippet/`` folder.

* ``Whippet/Quant/``: Whippet quantification of every sample. ``.psi.gz`` files contain PSI for all splicing nodes of the annotation (see the `Whippet documentation <https://github.com/timbitz/Whippet.jl#output-formats>`_), and ``.psi.ME.gz`` files the same table with MicroExonator's PSI for microexon nodes.
* ``Whippet/Delta/``: differential inclusion for each comparison, in Whippet's ``.diff.gz`` format. For easier reading, the nodes that correspond to microexons are also written to ``.microexons`` files: ``.diff.ME.microexons`` uses MicroExonator's PSI and should be preferred for microexons; ``.diff.microexons`` uses Whippet's own PSI. With ``downstream_only`` and ``Only_whippet``, only the ``.diff.gz`` files are produced.
