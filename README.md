# MicroExonator

MicroExonator is a Snakemake workflow for the de novo discovery and quantification of microexons (exons of 30 nt or less) from raw RNA-seq data, for any organism with a genome and a gene annotation. Compared with other methods, it is more sensitive for the smallest microexons and more specific at all lengths. It reports PSI values per sample and can test differential inclusion between groups of samples, either with its own statistical test or with [Whippet](https://github.com/timbitz/Whippet.jl) ([Sterne-Weiler et al. 2018](https://doi.org/10.1016/j.molcel.2018.08.018)). Single-cell RNA-seq data are supported through pseudo-bulk comparisons between cell types.

## MicroExonator 2.0.0 (beta)

This branch holds MicroExonator 2.0.0, now in beta. The main changes are:

- **More accurate PSI values.** Several counting problems that affected a sizeable share of microexons are fixed: reads longer than 100 nt, microexons annotated only as included, consecutive microexons, microexons that share a splice site with a longer exon, and junctions with a copy elsewhere in the genome.
- **Differential inclusion without Whippet.** MicroExonator now tests for differences between groups of samples itself, so Julia and Whippet are no longer required. Whippet can still be used.
- **Faster runs.** The slowest quantification steps are about 10 times faster.
- **New reports** that point out microexons and samples whose results need care.
- **Python 3**, and more reliable downloads from SRA.

If you have used an earlier version, start from a fresh clone and rerun all your samples, because PSI values from the two versions are not comparable. Two settings need attention:

- Bulk RNA-seq runs now need a `bulk_samples` file that assigns each sample to a condition. It is used by the new default filter for confident microexons. To use the original filter instead, set `filter_method : legacy_mixture`.
- Differential inclusion uses MicroExonator's own test by default. To use Whippet, set `delta_method : whippet`.

[`Examples/Runs/Template`](Examples/Runs/Template) has a commented starting configuration and example input files. It also shows what to change for paired-end data, or to measure only known microexons without searching for new ones.

The *Methods in Molecular Biology* protocol corresponds to the `MiMB` branch, which is kept unchanged for reproducibility.

## Installation

Install [Miniconda](https://docs.conda.io/en/latest/miniconda.html) (or any conda distribution), then create an environment with Snakemake 7.32.4, the version MicroExonator is tested with:

    conda install -n base -c conda-forge mamba
    mamba create -n snakemake_env -c conda-forge -c bioconda snakemake=7.32.4

Clone MicroExonator and check out the 2.0.0 beta:

    git clone https://github.com/hemberg-lab/MicroExonator
    cd MicroExonator
    git checkout refurbishment/legacy-fixes

Every other dependency is installed by Snakemake through conda the first time each step runs.

## Documentation

While 2.0.0 is in beta, its documentation is in the [`docs/source`](docs/source) folder of this branch:

- [Input files, configuration and cluster setup](docs/source/setup.rst)
- [Running MicroExonator and output files](docs/source/discovery_and_quantification.rst)
- [Differential inclusion](docs/source/differential_inclusion_analysis.rst)
- [All parameters](docs/source/parameters.rst)
- [Troubleshooting](docs/source/troubleshooting.rst)

The website, https://microexonator.readthedocs.io, still describes the previous version.

## Citation

Parada GE, Munita R, Georgakopoulos-Soares I, Fernandes HJR, Kedlian VR, Metzakopian E, Andres ME, Miska EA, Hemberg M (2021). MicroExonator enables systematic discovery and quantification of microexons across mouse embryonic development. *Genome Biology* 22:43. https://doi.org/10.1186/s13059-020-02246-2

## Contact

For questions, ideas, feature requests and bug reports, please open an [issue](https://github.com/hemberg-lab/MicroExonator/issues) or write to guillermo_parada@kcl.ac.uk.
