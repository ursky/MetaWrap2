# Planned features

Features not yet built. Items are removed when they ship; what each release added is in
[releases/](releases/).

Each item has a size tag:

- `[low]`: a tool swap, a new flag, or an extra output.
- `[moderate]`: a new module or an alternative method within the current structure.
- `[major]`: architecture, new data types, or scaling; more than one release.

> Citations give author, journal and year from memory, without a literature search. Check the
> exact reference and current version before citing this page.

## Principles

- New tools are added behind a flag. A default changes only after a recorded benchmark
  measurement, and the change is listed in the release notes and the migration table.
- New capability is a new module, or a command block in an existing one.
- Every tool gets a pinned conda environment with a committed lockfile, a database fingerprint, and
  a line in the run provenance.
- Prefer community standards: MIMAG quality (Bowers et al., *Nat Biotechnol* 2017), GTDB taxonomy
  (Parks et al., *Nat Biotechnol* 2018/2020), MIxS metadata (Yilmaz et al., *Nat Biotechnol*
  2011).
- Every new method is declared as an arm in `benchmarks/configurations.toml` and measured against a
  known-truth dataset (Sczyrba et al., *Nat Methods* 2017; Meyer et al., *Nat Methods* 2022).
  Quality and cost are reported side by side.

## Open from 2.1.2

Started or decided, each with a named blocker.

- `[low]` **GTDB-Tk as the `classify_bins` default**, replacing taxator-tk, which already prints a
  deprecation warning. Needs a measurement before the switch.
- `[moderate]` **PlasMAAG**, plasmid-aware binning on the assembly graph (*Nat Biotechnol* 2026).
  Blocked: PlasMAAG is not on bioconda. `assembly --keep-graph` (2.1.3) keeps the graph at a named
  path. On MEGAHIT the kept graph joins to no contig and 96.9% of its nodes are isolated, so a
  graph-aware tool gets no adjacency from it; see [Kept assembly graphs](#kept-assembly-graphs).
- `[moderate]` **VFDB virulence calls** in `amr`. Needs a measured comparison arm before it ships.
- `[moderate]` **InterProScan member databases** beyond Pfam-A, for genes KEGG cannot place.

## From the pipeline comparison

Gaps the comparison with four other end-to-end pipelines exposed
([Benchmarks](docs/benchmarks.md#3-end-to-end-pipelines)), most valuable first. The in-process
CheckM2 scoring item under [Bin refinement](#bin-refinement) is of the same size and stays there.

- `[major]` **Eukaryotic binning and QC.** MetaWrap2 cannot bin eukaryotes. Of the five pipelines
  compared, VEBA (`binning-eukaryotic`) and nf-core/mag (metaeuk) can. Candidates: EukRep (West
  et al., *Genome Res* 2018) or metaeuk (Levy Karin et al., *Microbiome* 2020) to split the
  assembly by domain, binning of the eukaryotic fraction, and EukCC 2 (Saary et al., *Genome Biol*
  2020) or BUSCO for completeness, since CheckM2's models are prokaryotic. On the CAMI3 toy dataset
  eukaryotes are 49.6% of the sequence and 2.3% of the genomes, so a prokaryotic pipeline leaves
  about half the assembled bases out of its bins there. The same split also decides whether a
  eukaryote-aware `score` tier is needed before the module ships.
- `[low]` **The other end-to-end pipelines as registered benchmark arms**: VEBA, nf-core/mag,
  Aviary and metagenome-ATLAS as `external` arms in `benchmarks/configurations.toml`, so a release
  re-measures them instead of running them by hand. Each needs its own conda environment, a
  co-assembly input and a bins path; ATLAS cannot co-assemble, so its arm has to be declared on
  per-sample input.
- `[moderate]` **A preset between `default` and `deep` for machines with no GPU.** Binning was 90%
  of MetaWrap2's measured cost in the comparison, and COMEBin on CPU almost all of that: about 0.95
  hours per training epoch on one deeply sequenced sample, around 33x its cost per epoch on a GPU.
  Removing COMEBin brings the whole pipeline to VEBA's cost and loses the bin set that contributes
  the most MAGs, and `metabat2_comebin` is still unmeasured
  ([Benchmarks](docs/benchmarks.md#11-limitations)), so what a CPU-only machine should run is
  undecided.

## Read QC

- `[low]` **Host removal against T2T-CHM13** (Nurk et al., *Science* 2022), which removes more human
  reads than hg38. `hostile` does this and masks microbial-homologous regions (Constantinides
  et al., *Bioinformatics* 2023). An alternative to bmtagger.
- `[low]` **Long-read QC**: NanoPlot for read statistics, chopper or filtlong for filtering (De
  Coster et al., *Bioinformatics* 2018/2023).
- `[low]` **MultiQC** to combine per-sample QC reports into one (Ewels et al., *Bioinformatics*
  2016).
- `[low]` **`read_qc --trimmer auto`**: measure read length and tail quality on the first reads,
  then choose fastp or trim-galore. Needs its own arm in `benchmarks/configurations.toml`, measured
  on `scn_bioreactor` and a CAMI2 dataset, before it ships.

## Assembly

- `[moderate]` **HiFi assemblers**: metaMDBG (Benoit et al., *Nat Biotechnol* 2024) and hifiasm-meta
  (Feng et al., *Nat Methods* 2022). HiFi often gives complete, circular MAGs. metaFlye is already
  supported.
- `[moderate]` **Hybrid assembly** of short and long reads: OPERA-MS (Bertrand et al., *Nat
  Biotechnol* 2019) or Unicycler (Wick et al., *PLoS Comput Biol* 2017).
- `[moderate]` **Long-read polishing** with racon (Vaser et al., *Genome Res* 2017) and medaka.

## Binning

- `[moderate]` **More binners**: GraphMB (Lamurias et al., *Bioinformatics* 2022, uses the assembly
  graph), MetaDecoder (Liu et al., *Microbiome* 2022), binny (Hickl et al., *NAR Genom Bioinform*
  2022). For GraphMB, see [Kept assembly graphs](#kept-assembly-graphs).
- `[moderate]` **Hi-C binning**: bin3C (DeMaere & Darling, *PeerJ* 2019) or MetaTOR (Baudry et al.,
  *Front Genet* 2019), which uses contact frequency to separate strains and place plasmids.

### Kept assembly graphs

Measured for a graph-aware refinement prototype that was later dropped. A graph that does not match
the assembly still parses but gives no result, so check both limits below.

- **MEGAHIT (the default assembler).** `megahit_toolkit contig2fastg` renames nodes to
  `NODE_<n>_length_..._ID_<n>`, which shares nothing with the `k141_<id>` contigs in
  `final_assembly.fasta`: the name join covered 0 of 7363 contigs. The kept graph is built from the
  largest k, whose contigs are already maximal paths, so only 3.1% of nodes have a neighbour (15.4%
  at k=59, 7.4% at k=99). Joining by sequence with minimap2 would fix the names and still leave
  almost no adjacency.
- **metaSPAdes.** `P` lines carry the FASTA's own scaffold names, so the join covers 5183 of 5183
  contigs, 100% of bp. Only 11.3% of contigs have a neighbour, and those linked and short enough
  to have gone unbinned hold 3.81% of assembled bp.

Both are from one single-sample assembly of 3M CAMI2 oral read pairs. Both assemblers resolve the
graph while building contigs, so the kept graph holds what the assembler could not resolve. It
does not hold the short contigs that binning missed. A graph method first needs a denser graph:
prefer metaSPAdes to MEGAHIT, and Hi-C or long reads to either.

## Bin refinement

Both built-in consolidators add unions and differences over cliques of the bin-overlap graph to the
Binning_refiner intersections and score every candidate with CheckM2. `--consolidator
strict-refiner`, the default in 2.1.6, gates that pool on `-c`/`-x` and ranks it with a lookahead
guard and `--contamination-weight`; on the Hadza sample and the faecal-transplant series it
recovered 267 and 115 clean HQ MAGs, against 260 and 104 for Binette and 230 and 99 for MetaWrap1
1.3.0 ([Benchmarks](docs/benchmarks.md#consolidators)). `--consolidator refiner` is the default now:
no completeness gate, ranking on CheckM2 completeness minus a weighted CheckM2 contamination term,
and admission on novel sequence ([Benchmarks](docs/benchmarks.md#the-refiner)).
MetaWrap1's method is `--mw1-refinement`.

- `[moderate]` **In-process CheckM2 scoring of candidates.** The 2.1.6 default used 26.7-51.7
  CPU-hours on CAMI2 against 2.2-3.1 for Binette, because CheckM2 predicts genes and runs DIAMOND
  on every candidate bin separately, and unions and differences make the pool 2.4-2.7x larger than
  intersections alone. Binette runs pyrodigal and DIAMOND once per assembly, builds each candidate's
  CheckM2 feature vector by summing per-contig counts and calls the models in process, about 17
  times faster per candidate. The same path would allow lifting the limits on the candidate pool
  (overlap gate, combination size), which exist to keep the number of CheckM2 runs affordable.
- `[low]` **Contig stripping from MAGScoT** (to measure next). MAGScoT removes the selected bin's
  contigs from an overlapping bin and scores the remainder in the next round instead of discarding
  it. Neither Binette nor `bin_refinement` does this.
- `[low]` **Uncapped clique size** (to measure next). Binette enumerates every subset of every
  maximal clique, so a genome split four or more ways can be rejoined.
- `[low]` **A union gate without a completeness floor** (to measure next). Binette unions bins of
  any completeness, so two clean fragments can be joined into a genome more complete than any input
  bin.
- Iteration (feeding a round's unions and differences back in as input bins) was measured and is
  not planned: three rounds changed the clean HQ count by one on the two datasets measured.

## Taxonomic profiling

- `[moderate]` **Read-level profilers**: MetaPhlAn 4 (Blanco-Míguez et al., *Nat Biotechnol* 2023),
  mOTUs (Ruscheweyh et al., *Microbiome* 2022), ganon (Piro et al., *Bioinformatics* 2020).

## Function

- `[moderate]` **eggNOG-mapper** for COG, GO and EC terms alongside KOfam (Cantalapiedra et al.,
  *MBE* 2021).
- `[moderate]` **Read-based pathway profiling** with HUMAnN 3 (Beghini et al., *eLife* 2021):
  UniRef gene families and MetaCyc pathways, stratified by species.
- `[moderate]` **Peptidases (MEROPS)** and **antiSMASH** as an optional deeper BGC caller next to
  GECCO.
- `[major]` **Genome-scale metabolic models**: gapseq (Zimmermann et al., *Genome Biol* 2021),
  CarveMe (Machado et al., *NAR* 2018), or metaGEM end to end (Zorrilla et al., *NAR* 2021).
- `[low]` **Per-genome-equivalent normalisation** with MicrobeCensus (Nayfach & Pollard, *Genome
  Biol* 2015).
- `[moderate]` **More differential-abundance tests** next to ANCOM-BC: MaAsLin2 (Mallick et al.,
  *PLoS Comput Biol* 2021) and ALDEx2 (Fernandes et al., *Microbiome* 2014).

## Strains, viruses and plasmids

- `[moderate]` **Strain-aware assembly and tracking**: Strainberry (Vicedomini et al., *Nat Commun*
  2021) and StrainGE (van Dijk et al., *Genome Biol* 2022).
- `[moderate]` **Plasmid reconstruction and typing** with MOB-suite (Robertson & Nash, *Microb
  Genom* 2018).

## Cohorts

- `[moderate]` **The held-out cohort for co-assembly grouping.** Every `group_samples` decision was
  made on the 50-sample gut cohort, whose 50 runs come from 18 donors, so grouping by similarity
  partly means grouping by donor
  ([Benchmarks](docs/benchmarks.md#4-co-assembly-grouping-for-cohorts)). The Baltic water cohort has
  no replicate structure and is the test of whether the margins hold; its 88-98 bp reads are also
  the first chance to measure Bin Chicken inside SingleM's read-length range. The grouping result
  stays an intermediate one until it reports.
- `[low]` **Re-measure the grouping arms with the shipped binners.** Every arm was binned with
  metaBAT2 alone and no refinement, so the MAG counts are below what `--preset default` or `deep`
  would give on the same partitions, and a different binner set could move the ranking.
- `[low]` **Sketch the QC'd reads on a first `cohort` pass.** `group_samples` runs before the plan
  is built, because the groups decide the assembly steps' arguments and the planner is static, so a
  first run sketches raw reads and says so. Adapters and host reads add noise to the sketch
  distance. Needs a planner that can build the steps after assembly once the grouping has run.
- `[low]` **Submit the grouping step under `--executor slurm`.** The driver runs it itself today,
  and sketching a cohort on a login node is not acceptable, so a Slurm study must either run
  `metawrap2 group_samples` as its own job first or group in the sheet.
- `[low]` **Group a cohort that mixes read layouts.** `group_samples` sketches the cohort in one
  `manysketch` call, so a cohort holding paired, single-end and interleaved samples is not grouped.
  One call per layout, with the signatures merged before the distance matrix, would cover it.
- `[low]` **A cohort diagnostic for whether grouping can help at all**, from one sketching pass:
  how much rare content is shared between samples. Measured against CAMI2 gastrointestinal's
  per-read truth it over-reads strict headroom tenfold (5.09% against 0.51%), because a k-mer is
  not a genome, while its breadth figure agrees to 0.4 percentage points (6.57% of rare k-mers in
  ≥3 samples against 6.9% of rare genomes). Useful to reject a cohort, not to size the effect, and
  it needs that caveat in its output.
- `[moderate]` **Per-sample module overrides in the sample sheet**: a `modules = {...}` key in a
  `[[samples]]` entry, on top of the global `[modules]` table, for a memory cap, a GPU or a
  different assembler for one sample.
- `[moderate]` **Community structure**: beta diversity and ordination of taxonomic and functional
  profiles, with MIxS sample metadata.

## Execution

- `[major]` **Workflow-engine backend**: run the modules under Nextflow (Di Tommaso et al., *Nat
  Biotechnol* 2017) or Snakemake (Mölder et al., *F1000Research* 2021), following nf-core/mag
  conventions (Krakau et al., *NAR Genom Bioinform* 2022).
- `[major]` **Cloud execution**: cloud batch or Kubernetes executors and object-store input/output.
  Docker and Apptainer images already exist, and `--executor slurm` shipped in 2.1.6.
- `[low]` **Divide the memory grant across parallel reassemblies.** `reassemble_bins --parallel`
  runs one SPAdes per thread and passes each of them the whole `-m` grant, so the concurrent
  assemblies can together ask for many times the memory the run was given. Each should get a share
  of it. The share changes what SPAdes is allowed to use, so it needs a benchmark arm: peak memory
  and bins improved against the serial path.

## Benchmarks

- `[low]` **Binette in the `consolidator` comparison**: an arm in
  `benchmarks/configurations.toml` running Binette on the same bin sets and assembly as the native
  arms. The 2.1.6 consolidator benchmark ran it outside the registry; as a registered arm it is
  re-measured with every change to `bin_refinement`. Binette's selection depends on the Python hash
  seed, so its arm should run under several seeds and report the range.
- `[moderate]` **Run the `consolidator` comparison with its refiner and strict-refiner arms.** The
  comparison now has one arm per built-in method, and neither has been run through it. That is the
  only missing piece of the evidence for the current default: the refiner has been scored
  against other tools through its own gold standard and never against the method it replaced
  ([Benchmarks](docs/benchmarks.md#the-refiner)).
- `[low]` **`gunc_pass_fraction` from the stats table.** `benchmark` reads the fraction from GUNC's
  own `maxCSS_level` report, so a run whose `.stats.tsv` carries the `gunc_pass` column but whose
  GUNC output directory has been deleted reports no value for the metric. Reading the column when
  the report is gone would score those runs, and GUNC's reports are the first thing deleted when a
  benchmark directory is trimmed.
- `[low]` **`benchmark run --adopt <study>:<step>=<variant>`**: use a finished study step as one
  arm of a comparison, so the default arm is not run a second time.

## Methods research

- `[major]` **Protein language models** (ESM-2; Lin et al., *Science* 2023) for proteins homology
  cannot annotate.
- `[major]` **DNA language models** for binning and contig classification. Benchmark before
  adopting.
- `[major]` **Learned bin refinement** as an alternative to the current consolidation.

## New data types

- `[major]` **A long-read-first default path** (HiFi or ONT) aimed at complete, circular MAGs.
- `[major]` **Metatranscriptomics** against recovered MAGs.
- `[major]` **Real-time nanopore analysis.**

## Reporting and standards

- `[low]` **Reference recovery report**: how many genomes from a supplied reference set (for
  example published MAGs from the same samples) a run recovered, by skani ANI and aligned fraction.
  It does not depend on CheckM, so it can check CheckM results on real samples.
- `[moderate]` **An interactive HTML report** for browsing MAGs and their functions.
- `[moderate]` **Submission support**: MIxS/MIMAG metadata, NCBI/ENA submission helpers, and
  provenance as RO-Crate.

## Databases

Still to add to `install-db`: eggNOG, MEROPS, antiSMASH, the remaining InterPro member databases,
and HUMAnN's ChocoPhlAn and UniRef90.

## Background reading

- Quince, Walker, Simpson, Loman, Segata. *Shotgun metagenomics, from sampling to analysis.* Nat
  Biotechnol, 2017.
- Sczyrba et al. *CAMI.* Nat Methods, 2017; Meyer et al. *CAMI II.* Nat Methods, 2022.
- Bowers et al. *MIMAG.* Nat Biotechnol, 2017.
- Parks et al. *GTDB.* Nat Biotechnol, 2018.
- Nayfach et al. *A genomic catalog of Earth's microbiomes.* Nat Biotechnol, 2021.
