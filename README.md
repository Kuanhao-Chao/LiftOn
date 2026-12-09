<p align="center">
  <img alt="LiftOn logo" src="https://storage.googleapis.com/storage.khchao.com/figures/LiftOn/LiftOn_color.png" width="90%">
</p>

<p align="center">
  <a href="https://github.com/Kuanhao-Chao/LiftOn/blob/main/LICENSE"><img alt="License: GPLv3" src="https://img.shields.io/badge/License-GPLv3-yellow.svg"></a>
  <a href="https://github.com/Kuanhao-Chao/LiftOn/releases"><img alt="Version v1.0.14" src="https://img.shields.io/badge/version-v1.0.14-blue"></a>
  <a href="https://pepy.tech/project/lifton"><img alt="PyPI downloads" src="https://static.pepy.tech/personalized-badge/lifton?period=total&units=abbreviation&left_color=grey&right_color=blue&left_text=PyPi%20downloads"></a>
  <a href="https://github.com/Kuanhao-Chao/LiftOn/releases"><img alt="GitHub downloads" src="https://img.shields.io/github/downloads/Kuanhao-Chao/lifton/total.svg?style=social&logo=github&label=Download"></a>
  <a href="https://github.com/Kuanhao-Chao/LiftOn/releases"><img alt="Platform: macOS/Linux" src="https://img.shields.io/badge/platform-macOS_/Linux-green.svg"></a>
  <a href="https://colab.research.google.com/github/Kuanhao-Chao/LiftOn/blob/main/notebook/lifton_example.ipynb"><img alt="Open in Colab" src="https://colab.research.google.com/assets/colab-badge.svg"></a>
</p>

LiftOn is a homology-based genome annotation lift-over tool that combines DNA alignments ([Liftoff](https://academic.oup.com/bioinformatics/article/37/12/1639/6035128?login=true), by [Dr. Alaina Shumate](https://scholar.google.com/citations?user=N3tXk7QAAAAJ&hl=en)) and protein alignments ([miniprot](https://academic.oup.com/bioinformatics/article/39/1/btad014/6989621), by [Dr. Heng Li](http://liheng.org)) to map annotations between assemblies of the same or different species.

The latest precomputed T2T-CHM13 annotation is available as [JHU_LiftOn_v1.0.14_chm13v2.0.gff3](ftp://ftp.ccb.jhu.edu/pub/data/LiftOn/JHU_LiftOn_v1.0.14_chm13v2.0.gff3), lifted from GRCh38.p14 RefSeq (release RS_2025_08) with LiftOn v1.0.14.

## What's new in v1.0.14

LiftOn now reads through declared recoded codons (RefSeq `transl_except` and Ensembl/GENCODE selenocysteine rows) so selenoproteins are not truncated at internal stops, and rewrites `transl_except` in the lifted model's own coordinates. It also follows each annotation's declared genetic code (`transl_table`). On GRCh38 to T2T-CHM13, the 53 transcripts of all 25 human selenoprotein genes now average 0.998 protein identity with none below 0.9 (v1.0.12 averaged 0.906 with 11 below 0.9 under the same evaluator), and all 13 human mitochondrial proteins match reference length (up from 8 of 13).

When miniprot finds a reference gene at a second unoccupied target locus (for example, after a whole-genome duplication), LiftOn now places it there by default. Pass `--no-rescue-second-locus` to keep single-locus placement.

v1.0.14 also handles GTF and sparse coding references more reliably, bounds isoform-rescue prefetch memory (`--rescue-max-inflight`), speeds up the windowed aligner, and fixes duplicated or intron-spanning CDS blocks, overlapping exons, and misbound trans-spliced gene fragments. See [CHANGELOG.md](https://github.com/Kuanhao-Chao/LiftOn/blob/main/CHANGELOG.md) for the full release notes and validation benchmarks.

### Defaults and compatibility flags

For targets over 4 Gb, LiftOn runs Liftoff/minimap2 before miniprot automatically so their index-memory peaks do not overlap (`--parallel-aligners` overrides). Passing `-t N` parallelizes alignment and per-locus processing by default, `-dir`/`--intermediate-dir` isolates concurrent runs, and `run_manifest.json` records commands, timings, and native process signals. LiftOn also detects flat prokaryotic GFF3 annotations automatically, copies reference attributes (`Dbxref`, `product`, `protein_id`) onto rebuilt `ID=cds-<transcript>` rows, and harmonizes coding transcripts to `mRNA`.

Between distant species, protein-coverage rescue, isoform rescue, and terminal stop-codon completion raised primary-assembly gene recall from 0.32-0.36 to 0.59-0.64 (human to zebrafish, chicken, and xenopus). Every output-affecting default added since v1.0.9 can be turned off to reproduce earlier versions or the *Genome Research* (2025) manuscript:

| Default behavior | Since | Opt-out flag |
|---|---|---|
| Place a reference gene at a second unoccupied target locus | v1.0.14 | `--no-rescue-second-locus` |
| Rescue compact-genome hits with at least 0.8 protein coverage | v1.0.12 | `--no-coverage-rescue-gate` |
| Carry matching isoforms onto miniprot-rescued genes | v1.0.12 | `--no-rescue-isoforms` |
| Extend miniprot-derived terminal CDS and exon by the downstream stop codon | v1.0.12 | `--no-orf-stop-completion` |
| Score miniprot's native CDS-only model as a third merge candidate | v1.0.10 | `--no-miniprot-candidate` |
| Lower the miniprot rescue identity floor (0.50 toward 0.30) as recall drops | v1.0.10 | `--no-adaptive-rescue-floor` |
| Rescue reference coding genes missed by DNA lift (`lifton_rescue=miniprot_only`) | v1.0.9 | `--no-miniprot-rescue` |
| Lift all gene-like top-level types (pseudogenes, `ncRNA_gene`, etc.) | v1.0.9 | `--gene-only` |
| Keep the higher-scoring model per transcript (best-of-outcome merge) | v1.0.9 | `--legacy-merge` |
| Use anchor-windowed alignment above ~2,500 aa / 8,000 nt to bound memory | v1.0.9 | `--full-dp-align` |

## Installation

LiftOn requires Python 3.10 or newer. Install the Python package from [PyPI](https://pypi.org/project/lifton/):

```bash
pip install lifton
```

Fresh standard lifts also require `minimap2` and `miniprot` on `PATH` (pip does not install them). Install both via Conda with strict channel priority:

```bash
conda install --override-channels -c conda-forge -c bioconda --strict-channel-priority minimap2 miniprot
```

Standard pip installs do not require `mappy` or a C compiler. If you want the optional experimental in-process Liftoff path, install `pip install "lifton[native]"` (requires a C compiler and zlib headers) or install prebuilt `mappy` from Conda. See the [installation guide](https://khchao.com/LiftOn/content/installation.html) for complete Conda, macOS, and Seqera/Wave setups.

To install from source:

```bash
git clone https://github.com/Kuanhao-Chao/LiftOn
cd LiftOn
python -m pip install .
```

## Quick start

Run LiftOn with a reference annotation (GFF3 or GTF), a target genome FASTA, and a reference genome FASTA:

```bash
lifton -g reference.gff3 -o lifton.gff3 target.fa reference.fa
```

For multi-threaded runs, extra gene copies, and isolated intermediate files:

```bash
lifton -g reference.gff3 -o out/lifton.gff3 -t 8 -copies -sc 0.95 -dir out/lifton_run target.fa reference.fa
```

See the [Quick Start Guide](https://khchao.com/LiftOn/content/quickstart.html) for a worked chromosome 22 walkthrough, or run the [Google Colab notebook](https://colab.research.google.com/github/Kuanhao-Chao/LiftOn/blob/main/notebook/lifton_example.ipynb).

## How LiftOn works

Given a reference genome <i>R</i>, its annotation <i>R</i><sub>A</sub>, and a target genome <i>T</i>, LiftOn transfers <i>R</i><sub>A</sub> onto <i>T</i> to produce <i>T</i><sub>A</sub>.

<p align="center">
  <img alt="Illustration of lifting annotations from a reference genome to a target genome" src="https://storage.googleapis.com/storage.khchao.com/figures/LiftOn/liftover_illustration.gif" width="672">
</p>

DNA-only lift-over ([Liftoff](https://academic.oup.com/bioinformatics/article/37/12/1639/6035128?login=true)) preserves gene structure and non-coding features well on close assemblies, but breaks down as sequences diverge and can leave frameshifts or premature stops in coding regions. Protein-to-genome alignment ([miniprot](https://github.com/lh3/miniprot)) tolerates divergence far better, but lacks UTRs, non-coding genes, and full locus structure (see the [FAQ on Liftoff and miniprot](https://khchao.com/LiftOn/content/how_to_page.html#why-lifton-qa)). LiftOn combines both through a [protein maximization algorithm](https://khchao.com/LiftOn/content/behind_scenes.html#protein-maximization-algorithm) and rescue pass:

1. In the *chaining* step, LiftOn translates the Liftoff and miniprot models at each locus, aligns them to the full-length reference protein, and chains the highest-scoring CDS segments together. For each transcript, it keeps the top-scoring model among the chained merge, Liftoff-only, and miniprot-native candidates.
2. In the *open reading frame (ORF) search*, LiftOn inspects coding transcripts with frameshifts or altered start or stop codons and searches alternative frames for the valid ORF that best matches the reference protein, honoring declared recodings and genetic codes.
3. In the *miniprot-only rescue* pass, LiftOn fills in reference coding genes that DNA alignment missed, as well as unoccupied second target loci, carrying over matching isoforms and terminal stop codons.

For worked cross-species comparisons, see the [Mouse to Rat](https://khchao.com/LiftOn/content/distant_species_liftover/liftover_mouse_2_rat.html#distant-species-liftover-mouse-to-rat), [Drosophila](https://khchao.com/LiftOn/content/distant_species_liftover/liftover_drosophila_erecta.html#distant-species-liftover-drosophila-melanogaster-2-erecta), and [Benchmarks](https://khchao.com/LiftOn/content/benchmarks.html) documentation.

## Inputs and outputs

### Inputs

- Target genome <i>T</i> in FASTA format
- Reference genome <i>R</i> in FASTA format
- Reference annotation <i>R</i><sub>A</sub> in GFF3 or GTF format

### Outputs

- Target annotation <i>T</i><sub>A</sub> (`lifton.gff3` by default), structurally validated before publication
- Working directory (`lifton_output/` by default, configurable with `-dir`):
  - `score.txt`: per-transcript DNA and protein sequence identities and mutation classifications
  - `run_manifest.json`: command, input SHA-256 fingerprints, tool versions, timings, counts, and native signals
  - `stats/`: mapped features, extra gene copies, and unmapped features
  - `liftoff/`, `miniprot/`, and `intermediate_files/`: intermediate alignments and databases

## Documentation

Full documentation is hosted at [khchao.com/LiftOn](https://khchao.com/LiftOn/).

| Section | Pages |
|---|---|
| Getting started | [Installation](https://khchao.com/LiftOn/content/installation.html), [Quick Start](https://khchao.com/LiftOn/content/quickstart.html), [User Manual](https://khchao.com/LiftOn/content/function_manual.html) |
| Examples | [Same species](https://khchao.com/LiftOn/content/same_species_liftover/index.html), [Closely related species](https://khchao.com/LiftOn/content/close_species_liftover/index.html), [Distantly related species](https://khchao.com/LiftOn/content/distant_species_liftover/index.html) |
| Reference | [Output files](https://khchao.com/LiftOn/content/output_explanation.html), [BigBed conversion](https://khchao.com/LiftOn/content/bigbed_conversion.html), [Gene and transcript counting](https://khchao.com/LiftOn/content/feature_counting.html), [Evaluation metrics](https://khchao.com/LiftOn/content/evaluation_metrics.html), [Benchmarks](https://khchao.com/LiftOn/content/benchmarks.html), [Behind the scenes](https://khchao.com/LiftOn/content/behind_scenes.html) |
| Project and help | [Large-genome troubleshooting](https://khchao.com/LiftOn/content/large_genome_resource_failures.html), [FAQ](https://khchao.com/LiftOn/content/how_to_page.html), [Changelog](https://github.com/Kuanhao-Chao/LiftOn/blob/main/CHANGELOG.md), [Development](https://khchao.com/LiftOn/content/development.html), [License](https://khchao.com/LiftOn/content/license.html), [Contact](https://khchao.com/LiftOn/content/contact.html) |

## Limitations

LiftOn's chaining step currently combines Liftoff with miniprot only. Extending it to additional annotation sources or assembled RNA-Seq transcripts, or merging LiftOn output with curated annotations, remains future work.

Multi-threaded runs (`-t N` / `--threads N`) parallelize both alignment and per-locus processing automatically, emitting output in deterministic order that matches `--threads 1` byte for byte.

## Support and contributors

Check the [documentation](https://khchao.com/LiftOn/) first. For usage questions, bug reports, or feature requests, open an issue on the [GitHub issue tracker](https://github.com/Kuanhao-Chao/LiftOn/issues).

LiftOn was designed and developed by [Kuan-Hao Chao](https://khchao.com/). Documentation was written by [Kuan-Hao Chao](https://khchao.com/) and [Alan Mao](https://github.com/am12), who also designed the LiftOn logo.

## Citation

If you use LiftOn, please cite:

- Kuan-Hao Chao, Jakob M. Heinz, Celine Hoh, Alan Mao, Alaina Shumate, Mihaela Pertea, and Steven L. Salzberg. *"Combining DNA and protein alignments to improve genome annotation with LiftOn."* **Genome Research** 35(2), 311-325 (2025). [https://doi.org/10.1101/gr.279620.124](https://doi.org/10.1101/gr.279620.124)
- Alaina Shumate and Steven L. Salzberg. *"Liftoff: accurate mapping of gene annotations."* **Bioinformatics** 37(12), 1639-1643 (2021). [https://doi.org/10.1093/bioinformatics/btaa1016](https://doi.org/10.1093/bioinformatics/btaa1016)

<p align="center">
  <img alt="Johns Hopkins University" src="https://storage.googleapis.com/storage.khchao.com/figures/jhu-logo-dark.png">
</p>
