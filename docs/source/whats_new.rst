.. _whats_new:

==========
What's new
==========

MicroExonator 2.0.0
===================

*Currently in beta (2.0.0-beta.1).*

MicroExonator 2.0.0 runs under Python 3, corrects several quantification problems that affected a sizeable share of microexons, and can test differential inclusion without Whippet. PSI values will differ from those of earlier versions, so do not mix results from both in one analysis.

In short:

* PSI is more accurate for long reads, for microexons annotated only as included, for consecutive microexons, for microexons that share a splice site with a longer exon, and for junctions with a copy in the genome.
* Differential inclusion works without installing Julia or Whippet. Whippet is still available.
* The slowest quantification steps are about 10 times faster.
* New reports flag microexons and samples whose results need care.
* The single-cell targets of the *Methods in Molecular Biology* chapter work again.

The ``MiMB`` branch, which accompanies that chapter, is unchanged.

.. _upgrading:

Upgrading from an earlier version
---------------------------------

Start from a fresh clone, and check these points before reusing an old ``config.yaml``:

* **Sample groups are now needed for bulk RNA-seq.** The default confidence filter reads the condition of each sample from a ``bulk_samples`` file (see :doc:`setup`). To keep the original filter, set ``filter_method : legacy_mixture``, which needs no such file.
* **Differential inclusion no longer uses Whippet by default.** Set ``delta_method : whippet`` to keep the Whippet route.
* **Corrected PSI is the default**, so ``use_corrected_PSI`` is no longer read. Set ``use_uncorrected_PSI : T`` to pass uncorrected values to Whippet.
* **Cluster resources.** ``Round2_bowtie_to_tags``, ``bowtie_to_genome`` and ``bowtie_genome_index`` now use 8 threads, and the FASTQ download steps use 4. Update your cluster configuration (see :ref:`cluster_resources`).
* **Old download scripts.** If you do reuse a folder, delete the scripts in ``download/`` that an earlier version wrote (see :doc:`troubleshooting`).

Use Snakemake 7.32.4, the version MicroExonator is tested with.

More accurate quantification
----------------------------

:doc:`how_it_works` explains each of these in detail.

* **Read length.** Reads longer than 100 nt used to over-count inclusion, and most of their junction reads were lost. The exon sequence on each side of a junction now follows ``max_read_len`` (default 150), and longer reads are trimmed to it. On simulated 150 nt reads, earlier versions overestimated PSI by 0.02 for microexons under 10 nt, 0.06 for 10 to 19 nt and 0.085 for 20 to 30 nt. See :ref:`read_length`.
* **Microexons annotated only as included.** Without an annotated skipping junction, skipping reads could not be counted and PSI stayed at 1. A skipping junction is now added for each of these introns (``synthetic_skip_tags``). See :ref:`skipping_tags`.
* **Consecutive microexons.** Reads that skip one microexon but include its neighbour, and reads on the junction between the two, are now counted for the right microexon (``consecutive_microexons``). See :ref:`consecutive`.
* **Microexons that share a splice site with a longer exon.** Reads from the longer exon were counted more than once, so PSI was underestimated, by 0.12 on average in simulations and by up to 0.37. Inclusion is now counted from the side the microexon does not share, and the longer exon counts once (``shared_splice_site_correction``). See :ref:`shared_site`.
* **Junctions with a copy in the genome.** Junction reads that also align to a genomic copy, such as a processed pseudogene, were always removed. They are now removed only if they fit the genome at least as well as the junction (``mismatch_aware_blacklist``). See :ref:`blacklist`.
* **Reads that fit several junctions.** The alignment that crosses a junction with the fewest mismatches is now used, instead of one picked arbitrarily. Ties are resolved in the same way in every run.
* **Paired-end SRA runs.** The two mates of a fragment now have distinct read names. Before, a junction read could be discarded because its mate aligned to the genome.
* **Known microexon files.** BED6 rows in ``ME_DB`` are read correctly, and BED12, BED6 and single-column rows can be mixed in one file.
* **Novel microexons.** ``min_number_files_detected`` now decides which novel microexons are quantified. Before, it was applied only by the original filter (``legacy_mixture``), after quantification.
* **Host introns of novel microexons.** Novel microexons are now quantified on every annotated intron that contains them, and with every annotated path through the neighbouring exons, as annotated ones are. Before, reads from their other introns, or from transcripts where they are next to another microexon, were not counted.
* **Read cut-off.** Corrected PSI files now follow ``min_reads_PSI``; the cut-off was fixed at 5 before.

The options named in parentheses can each be set to ``F`` to turn that correction off.

Differential inclusion without Whippet
--------------------------------------

``differential_inclusion`` now tests microexons with MicroExonator's own PSI and read counts. It applies Whippet's statistical model, so Julia and Whippet do not need to be installed. Given the same input, its ``DeltaPsi`` for microexons stayed within 0.03 of Whippet's in the datasets compared.

By default, only microexons that pass the confidence filter are tested. Set ``delta_microexons : all`` to test every microexon with enough reads (see :ref:`delta_microexons`).

Whippet remains the choice for testing other types of splicing events: set ``delta_method : whippet``. To run Whippet on the annotation alone, ``downstream_only : T`` is now enough. See :doc:`differential_inclusion_analysis`.

New reports
-----------

* ``Report/read_lengths.tsv``: read lengths per sample, with a warning for samples that look like another type of library.
* ``Report/ME_junction_genomic_copies.txt``: microexons whose junctions have an unspliced copy in the genome. Their PSI can be biased.
* ``Report/ME_ambiguous_positions.txt``: short microexons that fit more than one position in their intron.
* ``Report/ME_consecutive_runs.txt``: microexons next to other microexons.

Speed and reproducibility
-------------------------

* Extracting the microexon reads from each FASTQ file (``ME_reads``) and finding the introns that contain each microexon (``Get_ME_from_annotation``) are each about 10 times faster, with unchanged results.
* The two Bowtie alignment steps of quantification use 8 threads.
* Tags, junction lists and alignments are written in a fixed order, so repeating a run with the same software gives the same results.

Input data
----------

* **SRA runs** are downloaded with sra-tools 3 (``prefetch`` and ``fasterq-dump``). A failed download stops with an error that names the run, and is retried twice. Before, the failure only showed up in a later step.
* **Local FASTQ files** are cleaned as they are copied: some read names and ``+`` lines made Bowtie or Whippet fail. Files that need no cleaning are copied as they are. See :doc:`setup`.
* **Annotation.** A BED12 file without a GTF is enough again, except for the steps that use Whippet or Salmon.
* ``Optimize_hard_drive`` and ``validate_fastq_list`` work again for quantification.

Single-cell analysis
--------------------

* The ``snakepool``, ``quant_unpool_single_cell``, ``collapse_whippet`` and ``cluster_bams`` targets work again, and each comparison keeps its own number of pseudo-bulks and repeats.
* Microexons that are fully skipped in a pseudo-bulk are kept with a PSI of 0. They were left out before, so a mostly skipped microexon could pass the confidence filter.

See :doc:`single_cell_analysis`.

Configuration and examples
--------------------------

* ``Examples/Runs/Template`` is a starting configuration for 2.0.0, and the other examples have been updated.
* ``Examples/Cluster_config`` has a new PBS example, with resources measured on human data, and a corrected LSF example.
* ``working_directory`` is no longer needed; configurations that still have it keep working.
* Outdated configuration keys are reported at start-up in a single ``Note:`` line.
* The experimental Google Cloud Storage input (``google_path``) has been removed.
* MicroExonator is distributed under the MIT licence (see :doc:`licence`).

How this version was tested
---------------------------

Unit tests cover the counting rules, the generation of junction tags and the configuration options. An end-to-end test on simulated mouse reads with known PSI checks that the mean PSI of every scored microexon in every sample group is within 0.15 of its simulated value. Microexons whose junctions have a near copy in the genome are reported but not scored.

The single-cell targets have been checked by building their job plans, not yet by a complete run on real data.
