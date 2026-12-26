<p align="center">
  <img src="assets/banner.png"
       alt="Bioinformatics Tools — Single-Cell & Spatial Transcriptomics"
       width="100%">
</p>

A curated catalogue of the bioinformatics tools I published for single-cell, spatial omics, multimodal analysis, and related computational biology workflows. Entries are grouped by practical analysis task and include links to papers, code, and the source LinkedIn posts.

<!-- TOC -->
**Table of Contents**

- [Single-cell RNA-seq](#single-cell-rna-seq)
  - [Experimental Technologies](#experimental-technologies)
  - [Preprocessing & Quality Control](#preprocessing--quality-control)
  - [Batch Integration](#batch-integration)
  - [Dimensionality Reduction & Clustering](#dimensionality-reduction--clustering)
  - [Cell Type Annotation](#cell-type-annotation)
  - [Differential Expression & Marker Discovery](#differential-expression--marker-discovery)
  - [Trajectory Inference & Pseudotime](#trajectory-inference--pseudotime)
  - [RNA Velocity](#rna-velocity)
  - [Gene Regulatory Network Inference](#gene-regulatory-network-inference)
  - [Cell–Cell Communication](#cellcell-communication)
  - [Functional Enrichment & Pathway Analysis](#functional-enrichment--pathway-analysis)
  - [Multimodal Integration](#multimodal-integration)
  - [Simulation & Benchmarking](#simulation--benchmarking)
  - [Visualization & Interactive Exploration](#visualization--interactive-exploration)
  - [Immune Cell Identification & Immune Repertoire](#immune-cell-identification--immune-repertoire)
  - [Genotyping, CNV & Clonal/Lineage Inference](#genotyping-cnv--clonallineage-inference)
  - [Allele-Specific Expression](#allele-specific-expression)
  - [Perturbation Modeling & Virtual Cells](#perturbation-modeling--virtual-cells)
  - [Single-cell Proteomics](#single-cell-proteomics)
  - [Single-cell Hi-C](#single-cell-hi-c)
  - [Long-read & Isoform-resolved Analysis](#long-read--isoform-resolved-analysis)
  - [Epigenomics & Chromatin Accessibility](#epigenomics--chromatin-accessibility)
  - [Phenotype & Clinical Outcome Association](#phenotype--clinical-outcome-association)
  - [Metagenomics](#metagenomics)
- [Spatial Omics](#spatial-omics)
  - [Experimental Technologies](#experimental-technologies-1)
  - [Preprocessing & Quality Control](#preprocessing--quality-control-1)
  - [Cell Segmentation](#cell-segmentation)
  - [Spatial Cell Type Annotation](#spatial-cell-type-annotation)
  - [Spatial Differential Expression](#spatial-differential-expression)
  - [Spatially Variable Genes, Gene Prediction & Resolution Enhancement](#spatially-variable-genes-gene-prediction--resolution-enhancement)
  - [Spatial Domains & Tissue Architecture](#spatial-domains--tissue-architecture)
  - [Histology-integrated Analysis](#histology-integrated-analysis)
  - [Spatial Cell–Cell Communication](#spatial-cellcell-communication)
  - [Neighborhood & Microenvironment Analysis](#neighborhood--microenvironment-analysis)
  - [Spatiotemporal Dynamics](#spatiotemporal-dynamics)
  - [Spatial Perturbation Modeling](#spatial-perturbation-modeling)
  - [Spatial CNV & Clonal Inference](#spatial-cnv--clonal-inference)
  - [Multi-sample Spatial Integration](#multi-sample-spatial-integration)
  - [Visualization & Interactive Exploration](#visualization--interactive-exploration-1)
  - [Simulation & Benchmarking](#simulation--benchmarking-1)
- [Single-cell & Spatial Integration](#single-cell--spatial-integration)
  - [Deconvolution](#deconvolution)
  - [Spatial Cell Mapping & Reconstruction](#spatial-cell-mapping--reconstruction)
  - [Reference-guided Spatial Segmentation & Annotation](#reference-guided-spatial-segmentation--annotation)
  - [Benchmarking & Method Evaluation](#benchmarking--method-evaluation)
- [Foundation Models & LLMs](#foundation-models--llms)
  - [Single-cell Foundation Models](#single-cell-foundation-models)
  - [Spatial Foundation Models](#spatial-foundation-models)
  - [Histopathology Foundation Models](#histopathology-foundation-models)
  - [LLMs, Agents & Chat Assistants](#llms-agents--chat-assistants)
- [Infrastructure, Resources & Applications](#infrastructure-resources--applications)
  - [Data Infrastructure & Scalable Computing](#data-infrastructure--scalable-computing)
  - [Disease Genes, Drug Response & Discovery](#disease-genes-drug-response--discovery)
<!-- /TOC -->

## Single-cell RNA-seq

### Experimental Technologies

#### FixNCut
Method that employs reversible fixation to overcome the limitations posed by pancreatic digestive enzymes.
- Paper: [https://www.gastrojournal.org/article/S0016-5085(24)00130-6/fulltext](https://www.gastrojournal.org/article/S0016-5085(24)00130-6/fulltext)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7197112460644900864/](https://www.linkedin.com/feed/update/urn:li:share:7197112460644900864/)

#### IRIS
Deterministic single-cell platform that couples high-resolution imaging with droplet-based scRNA-seq to link morphology and transcriptomes at scale.
- Paper: [https://doi.org/10.1101/2025.11.28.690954](https://doi.org/10.1101/2025.11.28.690954)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7420405529304268800](https://www.linkedin.com/feed/update/urn:li:share:7420405529304268800)

#### microcapsule-integrated smRandom-seq
microcapsule-integrated smRandom-seq uses semipermeable PEGDA-dextran microcapsules to retain released nucleic acids for fixation-free high-throughput single-microbe RNA sequencing.
- Paper: [https://doi.org/10.1002/advs.77013](https://doi.org/10.1002/advs.77013)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7513969228782223361](https://www.linkedin.com/feed/update/urn:li:share:7513969228782223361)

#### MitoPerturb-Seq
Single-cell platform combining pooled CRISPR screening with multiome profiling to measure nuclear transcription, chromatin accessibility, gRNAs, mtDNA sequence, copy number and heteroplasmy.
- Code: [https://github.com/JvdAlab/mitoPerturb-Seq](https://github.com/JvdAlab/mitoPerturb-Seq)
- Paper: [https://doi.org/10.1038/s41594-026-01779-7](https://doi.org/10.1038/s41594-026-01779-7)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7452723483534426112](https://www.linkedin.com/feed/update/urn:li:share:7452723483534426112)

#### PERFF-seq
PERFF-seq (Programmable Enrichment via RNA Flow-FISH by sequencing) is a a novel assay to enrich and profile rare cell populations.
- Paper: [https://www.biorxiv.org/content/10.1101/2024.03.27.587039v1.full](https://www.biorxiv.org/content/10.1101/2024.03.27.587039v1.full)
- Protocol: [https://www.protocols.io/view/1-perff-seq-cell-and-nuclei-preparation-14egn3k6ql5d/v1](https://www.protocols.io/view/1-perff-seq-cell-and-nuclei-preparation-14egn3k6ql5d/v1)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7196028820825554945/](https://www.linkedin.com/feed/update/urn:li:share:7196028820825554945/)

#### Raman2RNA
Method integrating label-free hyperspectral Raman microscopy with scRNA-seq to non-destructively monitor single-cell gene expression in live cells and tissues.
- Paper: [https://www.nature.com/articles/s41587-023-02082-2](https://www.nature.com/articles/s41587-023-02082-2)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7157991014090039296/](https://www.linkedin.com/feed/update/urn:li:share:7157991014090039296/)

#### RoCK and ROI
Single-cell RNA-seq workflow that combines targeted RNA capture (RoCKseq) with region-specific priming (ROIseq) while preserving whole-transcriptome profiling.
- Paper: [https://doi.org/10.1038/s41467-025-66248-z](https://doi.org/10.1038/s41467-025-66248-z)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7426662762916851712](https://www.linkedin.com/feed/update/urn:li:share:7426662762916851712)

#### scBiopsy-seq
Living-cell nanopipette biopsy and digital microfluidics platform for repeated single-cell RNA sequencing from the same viable cell.
- Paper: [https://www.nature.com/articles/s41589-026-02375-y](https://www.nature.com/articles/s41589-026-02375-y)
- Code: [https://github.com/linl-linl/scBiopsy-seq](https://github.com/linl-linl/scBiopsy-seq)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7539968105104539648](https://www.linkedin.com/feed/update/urn:li:share:7539968105104539648)

#### scComplete-seq
ScComplete-seq, recently published in Nucleic Acids Research by Fatma Betül Dinçaslan, Shaun Wei Yang Ngang, Rui Zhen Tan & Lih Feng, made a remarkable advance in automated high-throughput single-cell total transcriptome profiling.
- Paper: [https://academic.oup.com/nar/article/53/14/gkaf699/8208114](https://academic.oup.com/nar/article/53/14/gkaf699/8208114)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7364693659667128322](https://www.linkedin.com/feed/update/urn:li:share:7364693659667128322)

#### scEpi2-seq
Single-cell multi-omic detection of DNA methylation and histone modifications.
- Paper: [https://www.nature.com/articles/s41592-025-02847-4](https://www.nature.com/articles/s41592-025-02847-4)
- Code: [https://github.com/BuysDB/SingleCellMultiOmics](https://github.com/BuysDB/SingleCellMultiOmics)
- Code: [https://github.com/cgeisenberger/taps-manuscript](https://github.com/cgeisenberger/taps-manuscript)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7378833536415514625](https://www.linkedin.com/feed/update/urn:li:share:7378833536415514625)

#### sci-Plex-GxE
Combined single-cell genetic and chemical screening platform (sci-Plex-Gene-by-Environment) probing thousands of gene-by-drug combinations across over a million single-cell transcriptomes.
- Paper: [https://www.cell.com/cell-genomics/fulltext/S2666-979X(23)00339-7](https://www.cell.com/cell-genomics/fulltext/S2666-979X(23)00339-7)
- Code: [https://github.com/cole-trapnell-lab/sci-Plex-GxE](https://github.com/cole-trapnell-lab/sci-Plex-GxE)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7162472963902980098/](https://www.linkedin.com/feed/update/urn:li:share:7162472963902980098/)

#### ScISOr-ATAC
ScISOr-ATAC combines isoform-resolved RNA-seq and ATAC-seq to measure splicing and chromatin accessibility simultaneously.
- Paper: [https://www.nature.com/articles/s41592-025-02847-4](https://www.nature.com/articles/s41592-025-02847-4)
- Code: [https://github.com/BuysDB/SingleCellMultiOmics](https://github.com/BuysDB/SingleCellMultiOmics)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7364707784442937344](https://www.linkedin.com/feed/update/urn:li:share:7364707784442937344)

#### scRepli-RamDA-seq (scRR-seq)
Single-cell multi-omics method that pairs high-resolution DNA replication timing with full-length total RNA-seq from the same cell.
- Paper: [https://www.nature.com/articles/s41467-025-64688-1](https://www.nature.com/articles/s41467-025-64688-1)
- Code: [https://github.com/mcbmieu/scRR-seq](https://github.com/mcbmieu/scRR-seq)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7426356741279285248](https://www.linkedin.com/feed/update/urn:li:share:7426356741279285248)

#### scTAM-seq
scTAM-seq addresses the critical challenges of noise and low throughput in single-cell DNA methylation analysis.
- Paper: [https://link.springer.com/article/10.1186/s13059-022-02796-7](https://link.springer.com/article/10.1186/s13059-022-02796-7)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7193914888161837058/](https://www.linkedin.com/feed/update/urn:li:share:7193914888161837058/)

#### SEC-seq
Secretion-Encoded single-cell Sequencing: captures individual cells together with their secretions, enabling simultaneous analysis of protein secretion and transcriptome.
- Website: [https://www.partillion.com/secseq](https://www.partillion.com/secseq)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7158413844564844545/](https://www.linkedin.com/feed/update/urn:li:share:7158413844564844545/)

#### SEQURNA
SEQURNA is a synthetic thermostable RNase inhibitor used during single-cell RNA-seq library preparation to preserve RNA and reduce off-target amplification.
- Paper: [https://doi.org/10.1038/s41467-024-52717-4](https://doi.org/10.1038/s41467-024-52717-4)
- Code: [https://github.com/reiniuslab/SEQURNA](https://github.com/reiniuslab/SEQURNA)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7540813693043945472](https://www.linkedin.com/feed/update/urn:li:share:7540813693043945472)

#### Single-cell multiplexing
Comparison of 10x Genomics CellPlex and Parse Biosciences Evercode multiplexing approaches for on downstream analysis using cerebellar organoids
- Paper: [https://doi.org/10.1016/j.isci.2026.114780](https://doi.org/10.1016/j.isci.2026.114780)
- Website: [https://cellxgene.cziscience.com/collections/0dd101f7-9829-44b3-a323-18b113eabeb4](https://cellxgene.cziscience.com/collections/0dd101f7-9829-44b3-a323-18b113eabeb4)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7437903870783193089](https://www.linkedin.com/feed/update/urn:li:ugcPost:7437903870783193089)

#### snPATHO-Seq
Single nucleus RNA profiling from FFPE samples.
- Paper: [https://www.biorxiv.org/content/10.1101/2022.08.23.505054v4.full](https://www.biorxiv.org/content/10.1101/2022.08.23.505054v4.full)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7145730397576896512/](https://www.linkedin.com/feed/update/urn:li:share:7145730397576896512/)

#### Soma-seq
Soma-seq is a method for simultaneous profiling of intracellular proteins and RNA in single somas from frozen human brain tissue.
- Paper: [https://doi.org/10.64898/2026.05.28.728561](https://doi.org/10.64898/2026.05.28.728561)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7484681812603183105](https://www.linkedin.com/feed/update/urn:li:ugcPost:7484681812603183105)

#### TAP-seq
Targeted Perturb-seq method that amplifies predefined genes and gRNAs from single-cell cDNA via multiplex semi-nested PCR, concentrating sequencing on selected targets to cut cost and improve detection of weak regulatory effects (e.g., enhancer screens).
- Code: [https://github.com/argschwind/TAPseq](https://github.com/argschwind/TAPseq)
- Paper: [https://www.nature.com/articles/s41592-020-0837-5](https://www.nature.com/articles/s41592-020-0837-5)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7472307276905693184](https://www.linkedin.com/feed/update/urn:li:share:7472307276905693184)

#### TIRTL-seq
Deep, quantitative, scalable and affordable paired αβ TCR repertoire sequencing workflow.
- Paper: [https://www.nature.com/articles/s41592-025-02907-9](https://www.nature.com/articles/s41592-025-02907-9)
- Code: [https://github.com/pogorely/TIRTL](https://github.com/pogorely/TIRTL)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7427372705324113922](https://www.linkedin.com/feed/update/urn:li:ugcPost:7427372705324113922)

#### TotalX
TotalX is a droplet-based single-cell total RNA-seq framework that adapts Smart-seq-total chemistry to the 10x Genomics 3′ platform for simultaneous capture of polyadenylated and non-polyadenylated RNAs.
- Paper: [https://doi.org/10.1038/s41587-026-03068-6](https://doi.org/10.1038/s41587-026-03068-6)
- Code: [https://github.com/alinaisakova/TotalX](https://github.com/alinaisakova/TotalX)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7478797545645846528](https://www.linkedin.com/feed/update/urn:li:share:7478797545645846528)

#### Vivo-seq
Droplet-based single-cell platform that integrates scRNA-seq with intracellular phospho-signaling via DES fixation.
- Paper: [https://doi.org/10.1016/j.celrep.2025.116006](https://doi.org/10.1016/j.celrep.2025.116006)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7404829727112396802](https://www.linkedin.com/feed/update/urn:li:share:7404829727112396802)

#### Zman-seq
In vivo scRNA-seq technology that adds a temporal dimension by time-stamping immune cells, revealing time-dependent transcriptomic events.
- Paper: [https://www.sciencedirect.com/science/article/pii/S009286742301317X](https://www.sciencedirect.com/science/article/pii/S009286742301317X)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7155877289551921153/](https://www.linkedin.com/feed/update/urn:li:share:7155877289551921153/)

#### Homotrimeric UMI Method
New unique-molecular-identifier design using homotrimeric nucleotide blocks to improve PCR/sequencing error correction and absolute molecular quantification accuracy.
- Paper: [https://www.nature.com/articles/s41592-024-02168-y](https://www.nature.com/articles/s41592-024-02168-y)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7167532299683520512/](https://www.linkedin.com/feed/update/urn:li:share:7167532299683520512/)

### Preprocessing & Quality Control

#### Ambient RNA Correction Strategies
Introduction to Ambient RNA Correction by 10X GENOMICS.
- Link: [https://www.10xgenomics.com/analysis-guides/introduction-to-ambient-rna-correction](https://www.10xgenomics.com/analysis-guides/introduction-to-ambient-rna-correction)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7147844228646174720/](https://www.linkedin.com/feed/update/urn:li:share:7147844228646174720/)

#### AmbientRemovalBenchmark
Extensible benchmarking pipeline for ambient RNA decontamination methods.
- Paper: [https://doi.org/10.64898/2026.01.13.699237](https://doi.org/10.64898/2026.01.13.699237)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7422299259326078977](https://www.linkedin.com/feed/update/urn:li:share:7422299259326078977)


#### CellDemux
Consensus genetic demultiplexing tool for single-cell, single-nuclei and paired snMultiome data, integrating modality-specific tools to identify non-empty droplets and singlets.
- Paper: [https://www.biorxiv.org/content/10.1101/2024.01.18.576186v1.full](https://www.biorxiv.org/content/10.1101/2024.01.18.576186v1.full)
- Code: [https://github.com/CiiM-Bioinformatics-group/CellDemux](https://github.com/CiiM-Bioinformatics-group/CellDemux)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7162747433528029185/](https://www.linkedin.com/feed/update/urn:li:share:7162747433528029185/)

#### Cellector
Computational method to detect rare foreign-genotype cells in single-cell RNA-seq datasets.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.03.26.714571v1](https://www.biorxiv.org/content/10.64898/2026.03.26.714571v1)
- Code: [https://github.com/wheaton5/cellector](https://github.com/wheaton5/cellector)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7458503823406530561](https://www.linkedin.com/feed/update/urn:li:share:7458503823406530561)

#### demuxSNP
Supervised scRNA-seq demultiplexing algorithm integrating cell hashing with SNP genotype information via a KNN classifier, improving accuracy for unassigned/uncertain cells.
- Paper: [https://www.biorxiv.org/content/10.1101/2024.04.22.590526v1](https://www.biorxiv.org/content/10.1101/2024.04.22.590526v1)
- Code: [https://bioconductor.org/packages/release/bioc/html/demuxSNP.html](https://bioconductor.org/packages/release/bioc/html/demuxSNP.html)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7197982192520564736/](https://www.linkedin.com/feed/update/urn:li:share:7197982192520564736/)

#### DISCERN
Deep generative network to reconstruct missing single-cell gene expression using a reference dataset and improve downstream analyses like cell clustering, cell type, and cell state identification
- Paper: [https://link.springer.com/article/10.1186/s13059-023-03049-x](https://link.springer.com/article/10.1186/s13059-023-03049-x)
- Code: [https://discern.readthedocs.io/en/latest/](https://discern.readthedocs.io/en/latest/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7130094669383802880/](https://www.linkedin.com/feed/update/urn:li:share:7130094669383802880/)

#### HTO Demultiplexing Benchmark
Comprehensive benchmark of seven leading hashtag-oligo (HTO) demultiplexing tools for scRNA-seq sample demultiplexing.
- Paper: [https://www.biorxiv.org/content/10.1101/2022.12.20.521313v3](https://www.biorxiv.org/content/10.1101/2022.12.20.521313v3)
- Code: [https://oshlacklab.com/hashtag-demux-paper/](https://oshlacklab.com/hashtag-demux-paper/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7139545142402752512/](https://www.linkedin.com/feed/update/urn:li:share:7139545142402752512/)

#### Improved scRNA-seq Reference Framework (nascent/mature mRNA)
Improved transcriptome reference framework distinguishing nascent and mature mRNA transcript targets to more accurately quantify single-cell and single-nucleus RNA-seq count matrices.
- Paper: [https://www.biorxiv.org/content/10.1101/2022.12.02.518832v3.full](https://www.biorxiv.org/content/10.1101/2022.12.02.518832v3.full)
- Code: [https://github.com/pachterlab/SHSOHMP_2024/](https://github.com/pachterlab/SHSOHMP_2024/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7200507077142757376/](https://www.linkedin.com/feed/update/urn:li:share:7200507077142757376/)

#### kb-python
Kallisto-bustools workflow adapted for bacterial scRNA-seq preprocessing, handling operons and short bacterial genes to deliver 50-200x speedups over alignment-based workflows while producing UMI-aware count matrices.
- Paper: [https://doi.org/10.64898/2025.12.04.692398](https://doi.org/10.64898/2025.12.04.692398)
- Code: [https://github.com/pachterlab/OBP_2025](https://github.com/pachterlab/OBP_2025)
- Code: [https://kallisto.readthedocs.io/](https://kallisto.readthedocs.io/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7467943769200373761](https://www.linkedin.com/feed/update/urn:li:share:7467943769200373761)

#### LATTE
Cross-species locus-level framework for defining and quantifying transposable element expression.
- Paper: [https://doi.org/10.64898/2026.03.28.714964](https://doi.org/10.64898/2026.03.28.714964)
- Code: [https://github.com/PengjuZ/LATTE](https://github.com/PengjuZ/LATTE)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7452352284375732224](https://www.linkedin.com/feed/update/urn:li:share:7452352284375732224)

#### Malva
Malva is a platform for ultrafast, reference-free interrogation of raw RNA sequence space in single-cell and spatial transcriptomics.
- Paper: [https://doi.org/10.1038/s41586-026-10975-w](https://doi.org/10.1038/s41586-026-10975-w)
- Code: [https://github.com/malva-bio/malva](https://github.com/malva-bio/malva)
- Website: [https://malva.mdc-berlin.de](https://malva.mdc-berlin.de)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7508531212903153664](https://www.linkedin.com/feed/update/urn:li:share:7508531212903153664)

#### scCensus
ScCensus is a new approach to evaluate and categorize off-target reads in single-cell RNA-sequencing (scRNA-seq) to provide distinct information about cell clusters and biomarkers.
- Paper: [https://www.biorxiv.org/content/10.1101/2024.01.29.577807v1.full](https://www.biorxiv.org/content/10.1101/2024.01.29.577807v1.full)
- Code: [https://github.com/COMBINE-lab/sc-census](https://github.com/COMBINE-lab/sc-census)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7177319541813723136/](https://www.linkedin.com/feed/update/urn:li:share:7177319541813723136/)

#### scQCenrich
scQCenrich is an interpretable R-based multi-metric quality control framework for post-cell-calling, droplet-based whole-cell single-cell RNA-seq.
- Paper: [https://doi.org/10.1038/s42003-026-10382-x](https://doi.org/10.1038/s42003-026-10382-x)
- Code: [https://github.com/lemonlyy755/scQCenrich](https://github.com/lemonlyy755/scQCenrich)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7495137707682361344](https://www.linkedin.com/feed/update/urn:li:share:7495137707682361344)

#### simpleaf
Program that simplifies single-cell data processing using the alevin-fry ecosystem, streamlining pseudoalignment-based quantification workflows.
- Paper: [https://academic.oup.com/bioinformatics/article/39/10/btad614/7295550](https://academic.oup.com/bioinformatics/article/39/10/btad614/7295550)
- Code: [https://github.com/COMBINE-lab/simpleaf](https://github.com/COMBINE-lab/simpleaf)
- Tutorial: [https://combine-lab.github.io/alevin-fry-tutorials/#blog](https://combine-lab.github.io/alevin-fry-tutorials/#blog)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7117448858766311424/](https://www.linkedin.com/feed/update/urn:li:share:7117448858766311424/)
- Love, DNA & Code blog posts: 
    - [https://lovednacodeblog.com/post/2025-07-28-alevinfry/](https://lovednacodeblog.com/post/2025-07-28-alevinfry/)
    - [https://lovednacodeblog.com/post/2025-08-06-alevinfry-vs-cellranger/](https://lovednacodeblog.com/post/2025-08-06-alevinfry-vs-cellranger/)

#### souporcell3
Enhanced genotype-based demultiplexing tool that robustly assigns pooled single-cell RNA-seq profiles to donors at large scale, including datasets with up to 64 donors.
- Paper: [https://doi.org/10.1093/bioinformatics/btag117](https://doi.org/10.1093/bioinformatics/btag117)
- Code: [https://github.com/wheaton5/souporcell](https://github.com/wheaton5/souporcell)
- LinkedIn posts:
  - [https://www.linkedin.com/feed/update/urn:li:ugcPost:7457425719610990592](https://www.linkedin.com/feed/update/urn:li:ugcPost:7457425719610990592)
  - [https://www.linkedin.com/feed/update/urn:li:share:7364699332102574080](https://www.linkedin.com/feed/update/urn:li:share:7364699332102574080)

#### Stealth Multiplet Detection Model
Poisson-based statistical model defining four multiplet types, including undetected 'stealth multiplets', to estimate hidden multiplet rates in multiplexed droplet-based scRNA-seq.
- Paper: [https://doi.org/10.1186/s12864-025-11835-z](https://doi.org/10.1186/s12864-025-11835-z)
- Code: [https://github.com/fnakaki/stealth-multiplet-notebook](https://github.com/fnakaki/stealth-multiplet-notebook)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7405185250223468544](https://www.linkedin.com/feed/update/urn:li:share:7405185250223468544)

#### Stellarscope
Computational pipeline for analyzing Transposable Elements (TEs) at the single-cell level.
- Paper: [https://www.cell.com/cell-reports-methods/fulltext/S2667-2375(25)00122-5](https://www.cell.com/cell-reports-methods/fulltext/S2667-2375(25)00122-5)
- Code: [https://github.com/nixonlab/stellarscope](https://github.com/nixonlab/stellarscope)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7159554733873995776/](https://www.linkedin.com/feed/update/urn:li:share:7159554733873995776/)

#### tidesurf
tidesurf is a Python command-line tool for accurate spliced, unspliced, and ambiguous quantification from 10x Genomics/Cell Ranger data.
- Paper: [https://doi.org/10.1371/journal.pone.0355867](https://doi.org/10.1371/journal.pone.0355867)
- Paper: [https://doi.org/10.5281/zenodo.19096002](https://doi.org/10.5281/zenodo.19096002)
- Code: [https://github.com/janschleicher/tidesurf](https://github.com/janschleicher/tidesurf)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7508918874118168576](https://www.linkedin.com/feed/update/urn:li:share:7508918874118168576)

#### umite
Smart-seq3 UMI counting pipeline focused on speed and a light memory footprint.
- Paper: [https://academic.oup.com/bioinformatics/advance-article/doi/10.1093/bioinformatics/btag075/8487129](https://academic.oup.com/bioinformatics/advance-article/doi/10.1093/bioinformatics/btag075/8487129)
- Code: [https://github.com/leoforster/umite](https://github.com/leoforster/umite)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7431020351582539776](https://www.linkedin.com/feed/update/urn:li:share:7431020351582539776)

### Batch Integration

#### ArchMap
Web platform that maps single-cell datasets to reference atlases using scArches models for cell-type annotation and collaborative analysis.
- Paper: [https://doi.org/10.1038/s41588-026-02756-y](https://doi.org/10.1038/s41588-026-02756-y)
- Code: [https://github.com/theislab/archmap_data/tree/mappingjob](https://github.com/theislab/archmap_data/tree/mappingjob)
- Code: [https://github.com/theislab/archmap/tree/mapjob](https://github.com/theislab/archmap/tree/mapjob)
- Website: [https://www.ArchMap.bio](https://www.ArchMap.bio)
- LinkedIn posts:
  - [https://www.linkedin.com/feed/update/urn:li:share:7515122392319467521](https://www.linkedin.com/feed/update/urn:li:share:7515122392319467521)
  - [https://www.linkedin.com/feed/update/urn:li:ugcPost:7519659294066282496](https://www.linkedin.com/feed/update/urn:li:ugcPost:7519659294066282496)

#### Batch Correction Benchmark
Evaluation of popular batch-correction methods
- Papers:
    - [https://www.biorxiv.org/content/10.1101/2024.03.19.585562v1.full](https://www.biorxiv.org/content/10.1101/2024.03.19.585562v1.full)
    - [https://link.springer.com/article/10.1186/s13059-019-1850-9](https://link.springer.com/article/10.1186/s13059-019-1850-9)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7196451104660848641/](https://www.linkedin.com/feed/update/urn:li:share:7196451104660848641/)

#### BENGAL
A comprehensive comparison of strategies for integrating single-cell RNA sequencing data across species and tool designed to benchmark cross-species integration strategies
- Paper: [https://www.nature.com/articles/s41467-023-41855-w](https://www.nature.com/articles/s41467-023-41855-w)
- Code: [https://github.com/Papatheodorou-Group/BENGAL](https://github.com/Papatheodorou-Group/BENGAL)
- LinkedIn posts:
  - [https://www.linkedin.com/feed/update/urn:li:share:7421589330646749184](https://www.linkedin.com/feed/update/urn:li:share:7421589330646749184)
  - [https://www.linkedin.com/feed/update/urn:li:share:7128366101410816006/](https://www.linkedin.com/feed/update/urn:li:share:7128366101410816006/)

#### CellDiffusion
Graph-based diffusion framework that models cell-cell associations to integrate scRNA-seq batches while preserving cell-type structure.
- Paper: [https://www.science.org/doi/10.1126/sciadv.aed4155](https://www.science.org/doi/10.1126/sciadv.aed4155)
- Code: [https://github.com/CZCBLab/CellDiffusion](https://github.com/CZCBLab/CellDiffusion)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7528130127826919424](https://www.linkedin.com/feed/update/urn:li:share:7528130127826919424)

#### Continual Learning (CL) & Relative Representations (RR) Mapping
Expand single-cell atlases and link observational atlases to perturbational datasets using robust case–control integration without catastrophic forgetting
- Paper: [https://www.biorxiv.org/content/10.64898/2026.03.03.708171v3](https://www.biorxiv.org/content/10.64898/2026.03.03.708171v3)
- Code: [https://github.com/theislab/comparative_atlas](https://github.com/theislab/comparative_atlas)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7455260196605607936](https://www.linkedin.com/feed/update/urn:li:ugcPost:7455260196605607936)

#### FedscGen
Federated learning framework for privacy-preserving batch effect correction of scRNA-seq data
- Paper: [https://link.springer.com/article/10.1186/s13059-025-03684-6](https://link.springer.com/article/10.1186/s13059-025-03684-6)
- Code: [https://github.com/Mohammad-Bakhtiari/FedscGen](https://github.com/Mohammad-Bakhtiari/FedscGen)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7364719704113868801](https://www.linkedin.com/feed/update/urn:li:share:7364719704113868801)

#### Harmony2
Redesigned, scalable single-cell integration algorithm that scales to atlas-size datasets (100M+ cells, 1,000+ batches) on commodity CPUs, with algorithmic safeguards (stabilized diversity penalty, batch pruning) that reduce overintegration.
- Code: [https://github.com/korsunskylab/harmonymanuscript2025](https://github.com/korsunskylab/harmonymanuscript2025)
- Paper: [https://doi.org/10.64898/2026.03.16.711825](https://doi.org/10.64898/2026.03.16.711825)
- Website: [https://github.com/immunogenomics/harmony](https://github.com/immunogenomics/harmony)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7473998414578589697](https://www.linkedin.com/feed/update/urn:li:ugcPost:7473998414578589697)

#### RIMA
Unsupervised neighbourhood-level method to rigorously match single-cell transcriptomic atlases for cross-species comparison.
- Code: [https://github.com/ma-jacques/RIMA](https://github.com/ma-jacques/RIMA)
- Paper: [https://doi.org/10.64898/2026.02.18.706600](https://doi.org/10.64898/2026.02.18.706600)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7444757244308541442](https://www.linkedin.com/feed/update/urn:li:share:7444757244308541442)

#### SCALEX
Deep-learning method that integrates single-cell data (such as scRNA-seq and scATAC-seq) by projecting heterogeneous datasets into a batch-invariant cell-embedding space. SCALEX projection also enables post hoc annotation of unknown cell-types in an existing cell space
- Paper: [https://www.nature.com/articles/s41467-022-33758-z](https://www.nature.com/articles/s41467-022-33758-z)
- Code: [https://github.com/jsxlei/SCALEX](https://github.com/jsxlei/SCALEX)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7127557939002753025/](https://www.linkedin.com/feed/update/urn:li:share:7127557939002753025/)

#### scDecorr
Self-supervised feature-decorrelation framework that learns batch-corrected single-cell representations without negative samples or cell-type annotations, using a Siamese setup plus domain-specific batch normalization to balance batch correction with biological conservation.
- Paper: [https://www.nature.com/articles/s41598-026-50586-z](https://www.nature.com/articles/s41598-026-50586-z)
- Code: [https://github.com/hayatlab/scdecorr](https://github.com/hayatlab/scdecorr)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7466113964112920576](https://www.linkedin.com/feed/update/urn:li:share:7466113964112920576)

#### scDILT
Model-based and constrained deep learning framework for single-cell Data Integration, Label Transferring, and clustering.
- Paper: [https://ieeexplore.ieee.org/document/10932718](https://ieeexplore.ieee.org/document/10932718)
- Code: [https://github.com/xianglin226/scDILT](https://github.com/xianglin226/scDILT)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7199380910398459904/](https://www.linkedin.com/feed/update/urn:li:share:7199380910398459904/)

#### scIB-E
Extended benchmarking and evaluation framework for single-cell integration that separates batch correction, inter- and intra-cell-type conservation.
- Paper: [https://link.springer.com/article/10.1186/s13059-025-03869-z](https://link.springer.com/article/10.1186/s13059-025-03869-z)
- Code: [https://github.com/Chenxin-Yi/scIB-E](https://github.com/Chenxin-Yi/scIB-E)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7419303049480790016](https://www.linkedin.com/feed/update/urn:li:share:7419303049480790016)

#### scPathOT
Pathway-informed universal domain adaptation framework that aligns single-cell RNA-seq datasets using pathway activity (KEGG, Reactome) with multi-view GNN fusion and adaptive unbalanced optimal transport, while protecting query-specific/unmatched cell populations from being forced into the reference.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.05.07.723423v1.full](https://www.biorxiv.org/content/10.64898/2026.05.07.723423v1.full)
- Code: Not shared in the bioRxiv paper
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7476535130065547264](https://www.linkedin.com/feed/update/urn:li:share:7476535130065547264)

#### scPoli
Semi-supervised generative deep learning method designed to integrate large-scale single-cell datasets while simultaneously generating multi-scale representations at both the cell level and the sample level
- Paper: [https://www.nature.com/articles/s41592-023-02035-2](https://www.nature.com/articles/s41592-023-02035-2)
- Code: [https://docs.scarches.org/en/latest/](https://docs.scarches.org/en/latest/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7176174499174772737/](https://www.linkedin.com/feed/update/urn:li:share:7176174499174772737/)

#### scSpecies
Deep learning method to align network architectures and latent representations of scRNA-seq datasets across species for cross-species comparison.
- Paper: [https://link.springer.com/article/10.1186/s13059-025-03866-2](https://link.springer.com/article/10.1186/s13059-025-03866-2)
- Code: [https://github.com/cschaech/scspecies_package](https://github.com/cschaech/scspecies_package)
- Code: [https://scspecies.readthedocs.io/en/latest/introduction.html](https://scspecies.readthedocs.io/en/latest/introduction.html)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7418942140241739777](https://www.linkedin.com/feed/update/urn:li:ugcPost:7418942140241739777)

#### SMAI
Computational framework for single-cell data. It features SMAI-test to statistically determine if two single-cell datasets should be integrated, and SMAI-align to preserve data structures without distortion during alignment. Also useful for spatial transcriptomics.
- Paper: [https://www.pnas.org/doi/10.1073/pnas.2313719121](https://www.pnas.org/doi/10.1073/pnas.2313719121)
- Code: [https://github.com/rongstat/SMAI](https://github.com/rongstat/SMAI)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7175152762924523520/](https://www.linkedin.com/feed/update/urn:li:share:7175152762924523520/)

#### STACAS
Novel semi-supervised integration tool designed specifically for single-cell RNA sequencing data.
- Paper: [https://www.nature.com/articles/s41467-024-45240-z](https://www.nature.com/articles/s41467-024-45240-z)
- Code: [https://github.com/carmonalab/STACAS](https://github.com/carmonalab/STACAS)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7190955137526358017/](https://www.linkedin.com/feed/update/urn:li:share:7190955137526358017/)

#### sysVI
Deep learning method for integrating datasets with strong batch effects.
- Paper: [https://www.biorxiv.org/content/10.1101/2023.11.03.565463v2](https://www.biorxiv.org/content/10.1101/2023.11.03.565463v2)
- Code: [https://docs.scvi-tools.org/en/stable/tutorials/notebooks/scrna/sysVI.html](https://docs.scvi-tools.org/en/stable/tutorials/notebooks/scrna/sysVI.html)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7365788399753932800](https://www.linkedin.com/feed/update/urn:li:share:7365788399753932800)

#### USADAE
USADAE is a dual-encoder adversarial autoencoder that separates biological signal from hidden covariates in RNA-seq data.
- Paper: [https://academic.oup.com/bib/article/27/3/bbag261/8698832?login=true](https://academic.oup.com/bib/article/27/3/bbag261/8698832?login=true)
- Code: [https://github.com/chenxuya/USADAE](https://github.com/chenxuya/USADAE)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7481334257777467392](https://www.linkedin.com/feed/update/urn:li:share:7481334257777467392)

### Dimensionality Reduction & Clustering

#### anticor_features
Computational algorithm for scRNA-seq cell-type identification addressing false-discovery-prone sub-clustering by improving the feature-selection step prior to unsupervised clustering.
- Paper: [https://www.nature.com/articles/s41467-023-43406-9](https://www.nature.com/articles/s41467-023-43406-9)
- Code: [https://bitbucket.org/scottyler892/anticor_features/src/main/](https://bitbucket.org/scottyler892/anticor_features/src/main/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7170072031969886208/](https://www.linkedin.com/feed/update/urn:li:share:7170072031969886208/)

#### Bonsai
Bayesian tree-based method that models high-dimensional single-cell data to infer developmental trajectories while preserving pairwise distances for visualization.
- Paper: [https://doi.org/10.1038/s41587-026-03220-2](https://doi.org/10.1038/s41587-026-03220-2)
- Website: [https://bonsai.unibas.ch](https://bonsai.unibas.ch)
- Website: [https://doi.org/10.5281/zenodo.20370956](https://doi.org/10.5281/zenodo.20370956)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7528840043138916352](https://www.linkedin.com/feed/update/urn:li:ugcPost:7528840043138916352)

#### CellMentor
Supervised NMF method that learns cell-type-informed factors from labeled scRNA-seq references and projects query cells into the resulting embedding.
- Paper: [https://doi.org/10.1038/s41467-025-67088-7](https://doi.org/10.1038/s41467-025-67088-7)
- Code: [https://github.com/petrenkokate/CellMentor](https://github.com/petrenkokate/CellMentor)
- Code: [https://github.com/petrenkokate/CellMentor_paper](https://github.com/petrenkokate/CellMentor_paper)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7529546938040537089](https://www.linkedin.com/feed/update/urn:li:share:7529546938040537089)

#### CellScope
Manifold-fitting framework that constructs multi-level cellular atlases with tree-structured visualizations.
- Paper: [https://www.nature.com/articles/s41467-025-67890-3](https://www.nature.com/articles/s41467-025-67890-3)
- Code: [https://github.com/zhigang-yao/CellScope](https://github.com/zhigang-yao/CellScope)
- Website: [https://cellscope.readthedocs.io/en/latest/](https://cellscope.readthedocs.io/en/latest/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7444478907535233024](https://www.linkedin.com/feed/update/urn:li:ugcPost:7444478907535233024)

#### Cellstates
Cellstates operates directly on raw data, automatically determining the optimal partition and cluster number. It simplifies the analysis without compromising the dataset's meaningful structure.
- Paper: [https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1012224](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1012224)
- Code: [https://github.com/nimwegenLab/cellstates](https://github.com/nimwegenLab/cellstates)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7138792428756520960/](https://www.linkedin.com/feed/update/urn:li:share:7138792428756520960/)

#### CellUntangler
Mixed‑curvature variational autoencoder that embeds cells into multiple latent subspaces to disentangle distinct biological signals in scRNA‑seq data.
- Paper: [https://doi.org/10.1016/j.xgen.2025.101073](https://doi.org/10.1016/j.xgen.2025.101073)
- Code: [https://github.com/Ding-Group/CellUntangler](https://github.com/Ding-Group/CellUntangler)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7425220255377063936](https://www.linkedin.com/feed/update/urn:li:share:7425220255377063936)

#### ClustoCell
Reference-free method discovers cell states and marker genes from single-cell transcriptomes using within-cell transcriptional architecture.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.08.20.746095v1](https://www.biorxiv.org/content/10.64898/2026.08.20.746095v1)
- Code: [https://github.com/asalavaty/celliverse](https://github.com/asalavaty/celliverse)
- Code: [https://github.com/asalavaty/CelliVerse-Project](https://github.com/asalavaty/CelliVerse-Project)
- R package: [https://cran.r-project.org/package=celliverse](https://cran.r-project.org/package=celliverse)
- Website: [https://huggingface.co/spaces/asalavaty/celliverse](https://huggingface.co/spaces/asalavaty/celliverse)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7520210921483386880](https://www.linkedin.com/feed/update/urn:li:ugcPost:7520210921483386880)

#### GAIA
Information-geometric framework for cell representation learning and inter-cell similarity measurement.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.02.25.707866v2.full](https://www.biorxiv.org/content/10.64898/2026.02.25.707866v2.full)
- Code: [https://github.com/Carroll105/GAIA](https://github.com/Carroll105/GAIA)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7440056269417250816](https://www.linkedin.com/feed/update/urn:li:share:7440056269417250816)

#### GatorSC
Representation learning framework that fuses three hierarchical graphs (global cell-cell, global gene-gene, local gene-gene) via a Mixture-of-Experts gating network, trained self-supervised for noise-robust embeddings across clustering, imputation and annotation tasks.
- Paper: [https://www.biorxiv.org/content/10.64898/2025.12.03.691688v2](https://www.biorxiv.org/content/10.64898/2025.12.03.691688v2)
- Code: [https://github.com/zhangzh1328/GatorSC](https://github.com/zhangzh1328/GatorSC)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7463851553725075456](https://www.linkedin.com/feed/update/urn:li:share:7463851553725075456)

#### IDEAS
Calculates the geometric Intrinsic Dimension (ID) of single-cell expression profiles to provide a cluster-free measure of cell potency and plasticity. It acts as an analytical proxy for Waddington's epigenetic landscape, identifying highly flexible stem-like states or intermediate cells based on the structural complexity of their transcriptomic data.
- Paper: [https://www.biorxiv.org/content/10.1101/2025.07.21.665922v1.full](https://www.biorxiv.org/content/10.1101/2025.07.21.665922v1.full)
- Code: [https://github.com/maddalenastn/IDEAS](https://github.com/maddalenastn/IDEAS)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7364705316988506112](https://www.linkedin.com/feed/update/urn:li:share:7364705316988506112)

#### mc-ASTRA
Python framework that integrates molecular, compositional and spatial sample descriptors with probabilistic group factor analysis to identify interpretable multicellular tissue programs.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.09.18.752722v1](https://www.biorxiv.org/content/10.64898/2026.09.18.752722v1)
- Code: [https://github.com/saezlab/mc-ASTRA](https://github.com/saezlab/mc-ASTRA)
- Paper: [https://doi.org/10.5281/zenodo.22280030](https://doi.org/10.5281/zenodo.22280030)
- Tutorial: [https://saezlab.github.io/mc-astra/tutorials/](https://saezlab.github.io/mc-astra/tutorials/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7515770175376392192](https://www.linkedin.com/feed/update/urn:li:ugcPost:7515770175376392192)

#### mcRigor
Detects dubious (heterogeneous) metacells and tunes partitioning hyperparameters across methods to enhance the rigor of metacell partitioning in single-cell data analysis
- Paper: [https://www.nature.com/articles/s41467-025-63626-5](https://www.nature.com/articles/s41467-025-63626-5)
- Code: [https://github.com/JSB-UCLA/mcRigor](https://github.com/JSB-UCLA/mcRigor)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7378825289302208512](https://www.linkedin.com/feed/update/urn:li:share:7378825289302208512)

#### meK-Means
mechanistic K-means integrates modalities through a unifying model of transcription to learn underlying, shared biophysical states to cluster cells.
- Paper: [https://www.nature.com/articles/s43588-024-00689-2](https://www.nature.com/articles/s43588-024-00689-2)
- Code: [https://monod-examples.readthedocs.io/en/latest/](https://monod-examples.readthedocs.io/en/latest/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7148660954484973568/](https://www.linkedin.com/feed/update/urn:li:share:7148660954484973568/)

#### pareto
Pareto-based archetypal analysis pipeline showing that most cell types' single-cell transcriptomes lie on low-dimensional simplicial polytopes, defining reproducible functional archetypes (e.g., macrophages, NK cells, T cells) across donors and tissues.
- Paper: [https://www.pnas.org/doi/10.1073/pnas.2530194123](https://www.pnas.org/doi/10.1073/pnas.2530194123)
- Code: [https://github.com/ggit12/pareto](https://github.com/ggit12/pareto)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7465407054648823808](https://www.linkedin.com/feed/update/urn:li:share:7465407054648823808)

#### ParTIpy
ParTIpy is an open-source Python package for scalable archetypal analysis and Pareto task inference in single-cell and spatial transcriptomics.
- Paper: [https://doi.org/10.1038/s44320-026-00209-6](https://doi.org/10.1038/s44320-026-00209-6)
- Code: [https://github.com/saezlab/ParTIpy](https://github.com/saezlab/ParTIpy)
- Tutorial: [https://partipy.readthedocs.io](https://partipy.readthedocs.io)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7494017828472352768](https://www.linkedin.com/feed/update/urn:li:share:7494017828472352768)

#### Recall
Recall (Calibrated Clustering with Artificial Variables) is a method for combating over-clustering in single-cell RNA sequencing data analysis
- Paper: [https://www.cell.com/ajhg/fulltext/S0002-9297(25)00061-8](https://www.cell.com/ajhg/fulltext/S0002-9297(25)00061-8)
- Code: [https://github.com/lcrawlab/recall](https://github.com/lcrawlab/recall)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7195711478841151488/](https://www.linkedin.com/feed/update/urn:li:share:7195711478841151488/)

#### ReconEval
ReconEval is a benchmark framework to systematically evaluate how well different single-cell latent representations support reconstruction of gene expression, including after latent-space perturbation modeling.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.06.15.731445v1](https://www.biorxiv.org/content/10.64898/2026.06.15.731445v1)
- Code: [https://github.com/theislab/ReconEval](https://github.com/theislab/ReconEval)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7492600999853924352](https://www.linkedin.com/feed/update/urn:li:ugcPost:7492600999853924352)

#### scClustBench
scClustBench is an R pipeline that evaluates single-cell RNA-seq clustering partitions across embeddings using label-free quality metrics and reproducibility checks.
- Paper: [https://doi.org/10.26508/lsa.202603861](https://doi.org/10.26508/lsa.202603861)
- Code: [https://github.com/rutgers-cailab/scClustBench/](https://github.com/rutgers-cailab/scClustBench/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7534663120888332288](https://www.linkedin.com/feed/update/urn:li:share:7534663120888332288)

#### scConcept
Transformer-based contrastive learning framework for technology-agnostic single-cell embeddings that directly optimizes biologically meaningful cell representations.
- Paper: [https://www.biorxiv.org/content/10.1101/2025.10.14.682419v1](https://www.biorxiv.org/content/10.1101/2025.10.14.682419v1)
- Code: [https://github.com/theislab/scConcept](https://github.com/theislab/scConcept)
- LinkedIn posts:
  - [https://www.linkedin.com/feed/update/urn:li:share:7411331989456175105](https://www.linkedin.com/feed/update/urn:li:share:7411331989456175105)
  - [https://www.linkedin.com/feed/update/urn:li:share:7399447314400141312](https://www.linkedin.com/feed/update/urn:li:share:7399447314400141312)

#### scDBic
Deep learning-based biclustering algorithm to improve cell clustering and identify key genes in scRNA-seq data.
- Paper: [https://academic.oup.com/bioinformatics/advance-article/doi/10.1093/bioinformatics/btag095/8499659](https://academic.oup.com/bioinformatics/advance-article/doi/10.1093/bioinformatics/btag095/8499659)
- Code: [https://github.com/Xiaoqi-Tang/scDBic](https://github.com/Xiaoqi-Tang/scDBic)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7441577034801147904](https://www.linkedin.com/feed/update/urn:li:ugcPost:7441577034801147904)

#### scellpam
Partitioning Around Medoids (PAM) (k-medoids) clustering and distance matrix calculations for massive single-cell RNA sequencing (scRNA-seq) datasets.
- Paper: [https://link.springer.com/article/10.1186/s12859-023-05569-6](https://link.springer.com/article/10.1186/s12859-023-05569-6)
- Code: [https://cran.r-project.org/web/packages/scellpam/index.html](https://cran.r-project.org/web/packages/scellpam/index.html)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7137697435161608192/](https://www.linkedin.com/feed/update/urn:li:share:7137697435161608192/)

#### scKD
Deep learning framework combining neighborhood-enhanced contrastive learning with self-knowledge distillation for improved scRNA-seq clustering.
- Paper: [https://academic.oup.com/bioinformatics/article/42/3/btag084/8489905](https://academic.oup.com/bioinformatics/article/42/3/btag084/8489905)
- Code: [https://github.com/A-qlh/sckd](https://github.com/A-qlh/sckd)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7449476848067055616](https://www.linkedin.com/feed/update/urn:li:share:7449476848067055616)

#### scLENS
Dimensionality reduction tool specifically developed to address the challenges of signal distortion and manual bias in scRNA-seq data analysis incorporating L2 normalization and leveraging random matrix theory (RMT) for noise filtering.
- Paper: [https://www.nature.com/articles/s41467-024-47884-3](https://www.nature.com/articles/s41467-024-47884-3)
- Code: [https://github.com/Mathbiomed/scLENS](https://github.com/Mathbiomed/scLENS)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7198243160584552448/](https://www.linkedin.com/feed/update/urn:li:share:7198243160584552448/)

#### scMVAF
scMVAF is a multi-view adaptive fusion clustering framework for single-cell RNA-seq.
- Paper: [https://academic.oup.com/bib/article/27/3/bbaf169/8698827?login=true](https://academic.oup.com/bib/article/27/3/bbaf169/8698827?login=true)
- Code: [https://github.com/LQXLE/scMVAF/](https://github.com/LQXLE/scMVAF/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7481608557478526976](https://www.linkedin.com/feed/update/urn:li:share:7481608557478526976)

#### scTGCL
Transformer-based graph contrastive learning framework for clustering single-cell RNA-seq data.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.03.28.714542v1](https://www.biorxiv.org/content/10.64898/2026.03.28.714542v1)
- Code: [https://github.com/ShoaibAbdullahKhan/scTGCL](https://github.com/ShoaibAbdullahKhan/scTGCL)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7456241408916627456](https://www.linkedin.com/feed/update/urn:li:share:7456241408916627456)

#### SifiNet
A robust and accurate method to identify feature gene sets and annotate cells bypassing traditional cell clustering stages.
- Paper: [https://academic.oup.com/nar/article/52/9/e46/7655783?login=false](https://academic.oup.com/nar/article/52/9/e46/7655783?login=false)
- Code: [https://github.com/jichunxie/sifinet](https://github.com/jichunxie/sifinet)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7197615523969323008/](https://www.linkedin.com/feed/update/urn:li:share:7197615523969323008/)

#### TOGGLE
Unsupervised self-supervised graph diffusion framework to resolve fine-grained functional heterogeneity and epigenetic memory in single cells.
- Code: [https://github.com/FullBlackWolf/TOGGLE?tab=readme-ov-file](https://github.com/FullBlackWolf/TOGGLE?tab=readme-ov-file)
- Paper: [https://doi.org/10.1101/2025.01.01.631041](https://doi.org/10.1101/2025.01.01.631041)
- Website: [https://fullblackwolf.github.io/TOGGLE/](https://fullblackwolf.github.io/TOGGLE/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7457796916454752257](https://www.linkedin.com/feed/update/urn:li:ugcPost:7457796916454752257)

#### ViScore & ViVAE
ViScore scores local and global structure preservation in single-cell RNA-seq embeddings, while ViVAE uses a regularized variational autoencoder to preserve multiscale structure.
- Paper: [https://www.cell.com/cell-systems/fulltext/S2405-4712(26)00242-5](https://www.cell.com/cell-systems/fulltext/S2405-4712(26)00242-5)
- Code: [https://github.com/saeyslab/ViVAE](https://github.com/saeyslab/ViVAE)
- Code: [https://github.com/saeyslab/ViScore](https://github.com/saeyslab/ViScore)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7534293449517236224](https://www.linkedin.com/feed/update/urn:li:ugcPost:7534293449517236224)
- 'Love, DNA & Code' blog post: [https://lovednacodeblog.com/post/2026-11-16-vivae-viscore/](https://lovednacodeblog.com/post/2026-11-16-vivae-viscore/)

### Cell Type Annotation

#### ArchMap
Web platform that maps single-cell datasets to reference atlases using scArches models for cell-type annotation and collaborative analysis.
- Paper: [https://doi.org/10.1038/s41588-026-02756-y](https://doi.org/10.1038/s41588-026-02756-y)
- Code: [https://github.com/theislab/archmap_data/tree/mappingjob](https://github.com/theislab/archmap_data/tree/mappingjob)
- Code: [https://github.com/theislab/archmap/tree/mapjob](https://github.com/theislab/archmap/tree/mapjob)
- Website: [https://www.ArchMap.bio](https://www.ArchMap.bio)
- LinkedIn posts:
  - [https://www.linkedin.com/feed/update/urn:li:share:7515122392319467521](https://www.linkedin.com/feed/update/urn:li:share:7515122392319467521)
  - [https://www.linkedin.com/feed/update/urn:li:ugcPost:7519659294066282496](https://www.linkedin.com/feed/update/urn:li:ugcPost:7519659294066282496)

#### cell-cycle-prediction_using_ML
cell-cycle-prediction_using_ML is a consensus-labeled deep learning and ensemble framework for three-phase (G1/S/G2M) cell-cycle prediction from scRNA-seq.
- Paper: [https://doi.org/10.1093/bib/bbag342](https://doi.org/10.1093/bib/bbag342)
- Code: [https://github.com/Mituvinci/cell-cycle-prediction_using_ML](https://github.com/Mituvinci/cell-cycle-prediction_using_ML)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7501627978783580161](https://www.linkedin.com/feed/update/urn:li:share:7501627978783580161)

#### CellMentor
Supervised NMF method that learns cell-type-informed factors from labeled scRNA-seq references and projects query cells into the resulting embedding.
- Paper: [https://doi.org/10.1038/s41467-025-67088-7](https://doi.org/10.1038/s41467-025-67088-7)
- Code: [https://github.com/petrenkokate/CellMentor](https://github.com/petrenkokate/CellMentor)
- Code: [https://github.com/petrenkokate/CellMentor_paper](https://github.com/petrenkokate/CellMentor_paper)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7529546938040537089](https://www.linkedin.com/feed/update/urn:li:share:7529546938040537089)

#### CellTypeAI
CellTypeAI uses local LLMs with retrieval-augmented context to annotate pre-clustered scRNA-seq datasets within Scanpy workflows.
- Paper: [https://academic.oup.com/bioinformatics/article/42/Supplement_2/btag425/8767271](https://academic.oup.com/bioinformatics/article/42/Supplement_2/btag425/8767271)
- Code: [https://github.com/rhdaw/celltypeai](https://github.com/rhdaw/celltypeai)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7512894718230470657](https://www.linkedin.com/feed/update/urn:li:ugcPost:7512894718230470657)

#### DeepScence
Deep learning framework designed to identify senescent cells across single-cell and spatial transcriptomics
- Paper: [https://www.cell.com/cell-genomics/fulltext/S2666-979X(25)00291-5](https://www.cell.com/cell-genomics/fulltext/S2666-979X(25)00291-5)
- Code: [https://github.com/anthony-qu/DeepScence](https://github.com/anthony-qu/DeepScence)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7401984074699018241](https://www.linkedin.com/feed/update/urn:li:share:7401984074699018241)

#### mLLMCelltype
mLLMCelltype is an iterative multi-LLM consensus framework for annotating scRNA-seq cell types using marker genes and tissue context.
- Paper: [https://doi.org/10.1101/2025.04.10.647852](https://doi.org/10.1101/2025.04.10.647852)
- Code: [https://github.com/cafferychen777/mLLMCelltype](https://github.com/cafferychen777/mLLMCelltype)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7486407700617093120](https://www.linkedin.com/feed/update/urn:li:ugcPost:7486407700617093120)

#### scATAcat
Cell-type annotation tool for scATAC-seq that co-embeds characterized bulk-ATAC prototype accessibility profiles with pseudobulk single-cell clusters in PCA space to assign labels by spatial distance.
- Paper: [https://academic.oup.com/nargab/article/6/4/lqae135/7815643](https://academic.oup.com/nargab/article/6/4/lqae135/7815643)
- Code: [https://github.com/aybugealtay/scATAcat](https://github.com/aybugealtay/scATAcat)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7164159071283994625/](https://www.linkedin.com/feed/update/urn:li:share:7164159071283994625/)

#### scGMB
scGMB is a deep learning method that integrates graph convolutional networks and the Mamba-based CellMamba architecture to classify single-cell RNA-seq data by jointly modeling cell-cell relationships and complex gene expression patterns.
- Paper: [https://doi.org/10.1049/syb2.70079](https://doi.org/10.1049/syb2.70079)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7494828670302449665](https://www.linkedin.com/feed/update/urn:li:share:7494828670302449665)

#### scPathOT
Pathway-informed universal domain adaptation framework that aligns single-cell RNA-seq datasets using pathway activity (KEGG, Reactome) with multi-view GNN fusion and adaptive unbalanced optimal transport, while protecting query-specific/unmatched cell populations from being forced into the reference.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.05.07.723423v1.full](https://www.biorxiv.org/content/10.64898/2026.05.07.723423v1.full)
- Code: Not shared in the bioRxiv paper
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7476535130065547264](https://www.linkedin.com/feed/update/urn:li:share:7476535130065547264)

#### scPML
Pathway-based multi-view learning model, uniquely designed to enhance cell type annotation by considering both cell-cell relationships and gene-gene interactions.
- Paper: [https://www.nature.com/articles/s42003-023-05634-z](https://www.nature.com/articles/s42003-023-05634-z)
- Code: [https://github.com/Kevis9/scPML](https://github.com/Kevis9/scPML)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7168561261939572737/](https://www.linkedin.com/feed/update/urn:li:share:7168561261939572737/)

#### scTOP
Parameter-free linear-algebra method for scRNA-seq representation and classification.
- Paper: [https://journals.biologists.com/dev/article/150/21/dev201873/334525/scTOP-physics-inspired-order-parameters-for](https://journals.biologists.com/dev/article/150/21/dev201873/334525/scTOP-physics-inspired-order-parameters-for)
- Code: [https://pypi.org/project/scTOP/](https://pypi.org/project/scTOP/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7438630516070768640](https://www.linkedin.com/feed/update/urn:li:share:7438630516070768640)

#### SifiNet
A robust and accurate method to identify feature gene sets and annotate cells bypassing traditional cell clustering stages.
- Paper: [https://academic.oup.com/nar/article/52/9/e46/7655783?login=false](https://academic.oup.com/nar/article/52/9/e46/7655783?login=false)
- Code: [https://github.com/jichunxie/sifinet](https://github.com/jichunxie/sifinet)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7197615523969323008/](https://www.linkedin.com/feed/update/urn:li:share:7197615523969323008/)

#### Stator
Data-driven method that identifies cell (sub)types and states without relying on cells’ local proximity in transcriptome space through deriving higher-order gene expression dependencies from a sparse gene-by-cell expression matrix.
- Paper: [https://link.springer.com/article/10.1038/s44320-024-00074-1](https://link.springer.com/article/10.1038/s44320-024-00074-1)
- Code: [https://github.com/AJnsm/Stator/tree/main](https://github.com/AJnsm/Stator/tree/main)
- Post: [https://www.linkedin.com/feed/update/urn:li:share:7154488285208141824/](https://www.linkedin.com/feed/update/urn:li:share:7154488285208141824/)

### Differential Expression & Marker Discovery

#### CellDEEP
Metacell-pooling framework for differential gene expression testing in single-cell RNA-seq.
- Paper: [https://academic.oup.com/nargab/article/8/4/lqag128/8960103](https://academic.oup.com/nargab/article/8/4/lqag128/8960103)
- Code: [https://github.com/sii-scRNA-Seq/CellDEEP](https://github.com/sii-scRNA-Seq/CellDEEP)
- Code: [https://github.com/YiyiChen0328/CellDEEP_analysis](https://github.com/YiyiChen0328/CellDEEP_analysis)
- LinkedIn posts:
  - [https://www.linkedin.com/feed/update/urn:li:ugcPost:7525948196112711682](https://www.linkedin.com/feed/update/urn:li:ugcPost:7525948196112711682)
  - [https://www.linkedin.com/feed/update/urn:li:share:7538615710353133568](https://www.linkedin.com/feed/update/urn:li:share:7538615710353133568)

#### ClustoCell
Reference-free method discovers cell states and marker genes from single-cell transcriptomes using within-cell transcriptional architecture.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.08.20.746095v1](https://www.biorxiv.org/content/10.64898/2026.08.20.746095v1)
- Code: [https://github.com/asalavaty/celliverse](https://github.com/asalavaty/celliverse)
- Code: [https://github.com/asalavaty/CelliVerse-Project](https://github.com/asalavaty/CelliVerse-Project)
- R package: [https://cran.r-project.org/package=celliverse](https://cran.r-project.org/package=celliverse)
- Website: [https://huggingface.co/spaces/asalavaty/celliverse](https://huggingface.co/spaces/asalavaty/celliverse)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7520210921483386880](https://www.linkedin.com/feed/update/urn:li:ugcPost:7520210921483386880)

#### cytoKernel
Kernel-based score test for differential expression (DE) analysis of scRNA-seq and high-dimensional cytometry data
- Paper: [https://academic.oup.com/bioinformatics/article/41/7/btaf399/8200825](https://academic.oup.com/bioinformatics/article/41/7/btaf399/8200825)
- Code: [https://github.com/Ghoshlab/cytoKernel](https://github.com/Ghoshlab/cytoKernel)
- Package: [https://bioconductor.org/packages/release/bioc/html/cytoKernel.html](https://bioconductor.org/packages/release/bioc/html/cytoKernel.html)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7364725770004377601](https://www.linkedin.com/feed/update/urn:li:share:7364725770004377601)

#### DEVIL
DEVIL is a scalable Bayesian Gamma-Poisson/Negative Binomial GLM framework for single-cell differential expression that treats patients as the unit of replication.
- Paper: [https://doi.org/10.1101/2025.07.24.666556](https://doi.org/10.1101/2025.07.24.666556)
- Code: [https://github.com/caravagnalab/devil](https://github.com/caravagnalab/devil)
- Website: [https://zenodo.org/records/20068224](https://zenodo.org/records/20068224)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7477719456312430592](https://www.linkedin.com/feed/update/urn:li:ugcPost:7477719456312430592)

#### dreamlet
Highly scalable differential expression (DE) analysis in massive single-cell or single-nucleus RNA sequencing (scRNA-seq/snRNA-seq) datasets (large cohort-scale studies featuring hundreds of donors and millions of cells)
- Paper: [https://www.biorxiv.org/content/10.1101/2023.03.17.533005v2](https://www.biorxiv.org/content/10.1101/2023.03.17.533005v2)
- Code: [https://gabrielhoffman.github.io/dreamlet/](https://gabrielhoffman.github.io/dreamlet/)
- Bioconductor talk: [https://www.youtube.com/watch?v=n-pEkMkXmaU](https://www.youtube.com/watch?v=n-pEkMkXmaU)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7117811199672483841/](https://www.linkedin.com/feed/update/urn:li:share:7117811199672483841/)

#### KnockoffCDGE
Knockoff-based summary-statistic pipeline that tests conditional (not marginal) gene-trait associations to distill direct-effect genes from standard differential expression hits, using GhostKnockoff with lasso on Z-scores to control the false discovery rate.
- Paper: [https://www.biorxiv.org/content/10.1101/2025.09.29.678272v2.full](https://www.biorxiv.org/content/10.1101/2025.09.29.678272v2.full)
- Code: [https://github.com/GuJQ5/KnockoffCDGE](https://github.com/GuJQ5/KnockoffCDGE)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7463234942173564928](https://www.linkedin.com/feed/update/urn:li:share:7463234942173564928)

#### LEMUR
Latent Embedding Multivariate Regression (LEMUR) method represents a new approach to differential expression analysis.
- Paper: [https://www.nature.com/articles/s41588-024-01996-0](https://www.nature.com/articles/s41588-024-01996-0)
- Code: [https://bioconductor.org/packages/release/bioc/html/lemur.html](https://bioconductor.org/packages/release/bioc/html/lemur.html)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7177968819410198529/](https://www.linkedin.com/feed/update/urn:li:share:7177968819410198529/)

#### Localized Marker Detector
Unsupervised method that defines marker genes based on locality of expression in the cell-cell similarity graph. Computes the LMD-score (LMDS) using diffusion-based redistribution, with lower scores indicating stronger localization
- Paper: [https://www.nature.com/articles/s42003-025-08485-y](https://www.nature.com/articles/s42003-025-08485-y)
- Code: [https://github.com/KlugerLab/LocalizedMarkerDetector](https://github.com/KlugerLab/LocalizedMarkerDetector)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7364713622977105921](https://www.linkedin.com/feed/update/urn:li:share:7364713622977105921)

#### Milo
Flexible and scalable tool designed for differential abundance testing in single-cell.
- Paper: [https://www.nature.com/articles/s41587-021-01033-z](https://www.nature.com/articles/s41587-021-01033-z)
- Code: [https://github.com/MarioniLab/miloR](https://github.com/MarioniLab/miloR)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7135976370286772225/](https://www.linkedin.com/feed/update/urn:li:share:7135976370286772225/)

#### OTMODE
OT-based non-parametric framework for detecting differential features in single-cell multi-omics data.
- Paper: [https://academic.oup.com/bioinformatics/advance-article/doi/10.1093/bioinformatics/btaf650/8363872](https://academic.oup.com/bioinformatics/advance-article/doi/10.1093/bioinformatics/btaf650/8363872)
- Code: [https://github.com/Eggong/OTMODE](https://github.com/Eggong/OTMODE)
- Code: [https://pypi.org/project/OTMODE/](https://pypi.org/project/OTMODE/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7417204702162972672](https://www.linkedin.com/feed/update/urn:li:ugcPost:7417204702162972672)

#### ruvPBPS
RUVIII-based correction of unwanted variation in pseudobulk DE analyses. 
- Paper: [https://academic.oup.com/nargab/article/7/4/lqaf179/8373957](https://academic.oup.com/nargab/article/7/4/lqaf179/8373957)
- Code: [https://github.com/esprietol/ruv-pseudobulk](https://github.com/esprietol/ruv-pseudobulk)
- Code: [https://github.com/esprietol/ruvPBPS](https://github.com/esprietol/ruvPBPS)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7424835978244288512](https://www.linkedin.com/feed/update/urn:li:ugcPost:7424835978244288512)

#### scLS
scLS uses Lomb-Scargle periodograms to detect dynamic and shifted pseudotime-associated differential expression in scRNA-seq trajectory analyses.
- Paper: [https://academic.oup.com/nar/article/54/13/gkag682/8735595](https://academic.oup.com/nar/article/54/13/gkag682/8735595)
- Code: [https://github.com/hiuchi/scLS](https://github.com/hiuchi/scLS)
- Code: [https://github.com/hiuchi/Iuchi_and_Hamada_2026](https://github.com/hiuchi/Iuchi_and_Hamada_2026)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7514585851901890560](https://www.linkedin.com/feed/update/urn:li:share:7514585851901890560)

#### scRNA-ML Biomarker Workflow
scRNA-ML Biomarker Workflow is an end-to-end machine-learning framework for discovering biomarkers from single-cell RNA-seq.
- Paper: [https://doi.org/10.3389/fbinf.2026.1767362](https://doi.org/10.3389/fbinf.2026.1767362)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7508190213668646913](https://www.linkedin.com/feed/update/urn:li:share:7508190213668646913)

#### sctrial
Python package for participant-level differential analysis of longitudinal single-cell RNA-seq studies, replacing cell-level testing with participant-level pseudobulk and difference-in-differences estimands to avoid pseudoreplication.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.04.02.716219v1](https://www.biorxiv.org/content/10.64898/2026.04.02.716219v1)
- Code: [https://github.com/TheOmarLab/sctrial](https://github.com/TheOmarLab/sctrial)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7460333635158740993](https://www.linkedin.com/feed/update/urn:li:share:7460333635158740993)

#### tradeSeq
‍‍trajectory-based differential expression analysis by inferring smooth functions for gene expression measures along pseudotime for each lineage using generalized additive models
- Paper: [https://www.nature.com/articles/s41467-020-14766-3](https://www.nature.com/articles/s41467-020-14766-3)
- Code: [https://www.bioconductor.org/packages/release/bioc/html/tradeSeq.html](https://www.bioconductor.org/packages/release/bioc/html/tradeSeq.html)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7137017480358600704/](https://www.linkedin.com/feed/update/urn:li:share:7137017480358600704/)

### Trajectory Inference & Pseudotime

#### Bonsai
Bayesian tree-based method that models high-dimensional single-cell data to infer developmental trajectories while preserving pairwise distances for visualization.
- Paper: [https://doi.org/10.1038/s41587-026-03220-2](https://doi.org/10.1038/s41587-026-03220-2)
- Website: [https://bonsai.unibas.ch](https://bonsai.unibas.ch)
- Website: [https://doi.org/10.5281/zenodo.20370956](https://doi.org/10.5281/zenodo.20370956)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7528840043138916352](https://www.linkedin.com/feed/update/urn:li:ugcPost:7528840043138916352)

#### CellPace
Temporal diffusion-forcing framework that learns continuous developmental dynamics from single-cell data.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.02.25.707938v1](https://www.biorxiv.org/content/10.64898/2026.02.25.707938v1)
- Code: [https://github.com/Emad-COMBINE-lab/CellPace-release](https://github.com/Emad-COMBINE-lab/CellPace-release)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7440440547678322688](https://www.linkedin.com/feed/update/urn:li:share:7440440547678322688)

#### CellRank
Modular, robust and scalable framework that models cell-state dynamics probabilistically using Markov chains.
- Paper: [https://www.nature.com/articles/s41592-024-02303-9](https://www.nature.com/articles/s41592-024-02303-9)
- Paper V2: [https://www.nature.com/articles/s41596-025-01314-w](https://www.nature.com/articles/s41596-025-01314-w)
- Code: [https://github.com/theislab/cellrank](https://github.com/theislab/cellrank)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7437519549731823616](https://www.linkedin.com/feed/update/urn:li:share:7437519549731823616)

#### CellTempo
Temporal single-cell AI model that forecasts long-range cell-state trajectories from scRNA-seq snapshot data.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.02.08.704720v1](https://www.biorxiv.org/content/10.64898/2026.02.08.704720v1)
- Code: [https://github.com/EperLuo/CellTempo](https://github.com/EperLuo/CellTempo)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7429909402524155904](https://www.linkedin.com/feed/update/urn:li:share:7429909402524155904)

#### CytoTRACE 2
Gene-set binary network that predicts developmental potency classes and calibrated potential scores from single-cell RNA-seq profiles.
- Paper: [https://doi.org/10.1038/s41592-025-02857-2](https://doi.org/10.1038/s41592-025-02857-2)
- Code: [https://github.com/digitalcytometry/cytotrace2](https://github.com/digitalcytometry/cytotrace2)
- Website: [https://cytotrace2.stanford.edu](https://cytotrace2.stanford.edu)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7531376762048389120](https://www.linkedin.com/feed/update/urn:li:share:7531376762048389120)

#### FIERCE
FIERCE is a bottom-up framework that reconstructs single-cell differentiation trajectories by predicting changes in transcriptional entropy.
- Paper: [https://academic.oup.com/bioinformatics/advance-article/doi/10.1093/bioinformatics/btag516/8733396?login=false](https://academic.oup.com/bioinformatics/advance-article/doi/10.1093/bioinformatics/btag516/8733396?login=false)
- Code: [https://github.com/bicciatolab/FIERCE](https://github.com/bicciatolab/FIERCE)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7504164703942729729](https://www.linkedin.com/feed/update/urn:li:share:7504164703942729729)

#### GeneTrajectory
Shifts the focus from cell-centric to gene-centric analysis in single-cell studies, using optimal-transport metrics to map gene trajectories across cell graphs.
- Paper: [https://www.nature.com/articles/s41587-024-02186-3](https://www.nature.com/articles/s41587-024-02186-3)
- Code: [https://github.com/KlugerLab/GeneTrajectory](https://github.com/KlugerLab/GeneTrajectory)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7194577760357408768/](https://www.linkedin.com/feed/update/urn:li:share:7194577760357408768/)

#### Lamian
Statistical framework for multi-sample pseudotime analysis in scRNA-seq. Adjusts for both biological and technical variations, enabling researchers to detect changes in gene programs along cell trajectories under varying conditions.
- Paper: [https://www.nature.com/articles/s41467-023-42841-y](https://www.nature.com/articles/s41467-023-42841-y)
- Code: [https://github.com/Winnie09/Lamian](https://github.com/Winnie09/Lamian)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7134122910230716416/](https://www.linkedin.com/feed/update/urn:li:share:7134122910230716416/)

#### MoCoO
Modular framework combining a VAE backbone, Neural ODE regularisation, momentum- and prototype-contrastive learning, and a flow-matching refinement for improved scRNA-seq representation and trajectory inference.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.03.27.714791v1-0](https://www.biorxiv.org/content/10.64898/2026.03.27.714791v1-0)
- Code: [https://github.com/PeterPonyu/MoCoO](https://github.com/PeterPonyu/MoCoO)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7453087987086749696](https://www.linkedin.com/feed/update/urn:li:share:7453087987086749696)

#### pseudodynamics+
Physics-informed neural network framework to reconstruct time-resolved single-cell population dynamics.
- Paper: [https://www.biorxiv.org/content/10.64898/2025.11.30.691399v1](https://www.biorxiv.org/content/10.64898/2025.11.30.691399v1)
- Code: [https://github.com/Gottgens-lab/pseudodynamics_plus](https://github.com/Gottgens-lab/pseudodynamics_plus)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7433966886205419521](https://www.linkedin.com/feed/update/urn:li:share:7433966886205419521)

#### Sceptic
SVM-based supervised pseudotime inference method for single-cell sequencing and imaging data
- Paper: [https://link.springer.com/article/10.1186/s13059-025-03679-3](https://link.springer.com/article/10.1186/s13059-025-03679-3)
- Code: [https://github.com/Noble-Lab/Sceptic](https://github.com/Noble-Lab/Sceptic)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7364717591958904834](https://www.linkedin.com/feed/update/urn:li:share:7364717591958904834)

#### scLANE
builds upon the marge modeling framework to characterize trajectory’s effects on gene expression using negative binomial GLMs, GEEs, or GLMMs depending on the experimental design & biological questions of interest
- Paper: [https://academic.oup.com/nar/article/54/2/gkaf1494/8425303](https://academic.oup.com/nar/article/54/2/gkaf1494/8425303)
- Code: [https://github.com/jr-leary7/scLANE](https://github.com/jr-leary7/scLANE)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7168138063192305664/](https://www.linkedin.com/feed/update/urn:li:share:7168138063192305664/)

#### scLS
scLS uses Lomb-Scargle periodograms to detect dynamic and shifted pseudotime-associated differential expression in scRNA-seq trajectory analyses.
- Paper: [https://academic.oup.com/nar/article/54/13/gkag682/8735595](https://academic.oup.com/nar/article/54/13/gkag682/8735595)
- Code: [https://github.com/hiuchi/scLS](https://github.com/hiuchi/scLS)
- Code: [https://github.com/hiuchi/Iuchi_and_Hamada_2026](https://github.com/hiuchi/Iuchi_and_Hamada_2026)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7514585851901890560](https://www.linkedin.com/feed/update/urn:li:share:7514585851901890560)

#### Temporal Multi-Omics
Temporal Multi-Omics is a transformer-based framework that learns signed, cell-state-conditional regulatory lags between chromatin accessibility (ATAC) and gene expression (RNA) using asymmetric cross-modal attention.
- Paper: [https://doi.org/10.64898/2026.06.08.730880](https://doi.org/10.64898/2026.06.08.730880)
- Code: [https://github.com/phabel-LD/TemporalMultiOmics](https://github.com/phabel-LD/TemporalMultiOmics)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7492291954593017856](https://www.linkedin.com/feed/update/urn:li:share:7492291954593017856)

#### tradeSeq
‍‍trajectory-based differential expression analysis by inferring smooth functions for gene expression measures along pseudotime for each lineage using generalized additive models
- Paper: [https://www.nature.com/articles/s41467-020-14766-3](https://www.nature.com/articles/s41467-020-14766-3)
- Code: [https://www.bioconductor.org/packages/release/bioc/html/tradeSeq.html](https://www.bioconductor.org/packages/release/bioc/html/tradeSeq.html)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7137017480358600704/](https://www.linkedin.com/feed/update/urn:li:share:7137017480358600704/)

### RNA Velocity

#### ddHodge
Computational framework based on Hodge decomposition to reconstruct high-dimensional vector fields from paired position-velocity data.
- Paper: [https://www.nature.com/articles/s41467-025-67782-6](https://www.nature.com/articles/s41467-025-67782-6)
- Code: [https://github.com/kazumits/ddHodge.jl](https://github.com/kazumits/ddHodge.jl)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7427020627393290241](https://www.linkedin.com/feed/update/urn:li:ugcPost:7427020627393290241)

#### DynaVelo
DynaVelo uses a generative neural ODE to model joint RNA expression and TF-motif accessibility dynamics in single-cell multiome data, infer regulatory trajectories, and simulate perturbation responses.
- Paper: [https://doi.org/10.1038/s41587-026-03348-1](https://doi.org/10.1038/s41587-026-03348-1)
- Code: [https://github.com/karbalayghareh/DynaVelo](https://github.com/karbalayghareh/DynaVelo)
- Website: [https://doi.org/10.6084/m9.figshare.29169602](https://doi.org/10.6084/m9.figshare.29169602)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7522747635749978112](https://www.linkedin.com/feed/update/urn:li:share:7522747635749978112)

#### FIERCE
FIERCE is a bottom-up framework that reconstructs single-cell differentiation trajectories by predicting changes in transcriptional entropy.
- Paper: [https://academic.oup.com/bioinformatics/advance-article/doi/10.1093/bioinformatics/btag516/8733396?login=false](https://academic.oup.com/bioinformatics/advance-article/doi/10.1093/bioinformatics/btag516/8733396?login=false)
- Code: [https://github.com/bicciatolab/FIERCE](https://github.com/bicciatolab/FIERCE)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7504164703942729729](https://www.linkedin.com/feed/update/urn:li:share:7504164703942729729)

#### NeuroVelo
Combines optimal linear projection learning with a non-linear low-dimensional dynamical system, enhancing both interpretability and predictive power to reconstruct temporal cellular dynamics from static single-cell transcriptomics data
- Paper: [https://www.biorxiv.org/content/10.1101/2023.11.17.567500v4](https://www.biorxiv.org/content/10.1101/2023.11.17.567500v4)
- Code: [https://github.com/idriskb/NeuroVelo](https://github.com/idriskb/NeuroVelo)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7143857835028787200/](https://www.linkedin.com/feed/update/urn:li:share:7143857835028787200/)

#### RegVelo
RegVelo is a Bayesian deep generative model that jointly infers single-cell splicing dynamics, gene-wise latent times, and a gene regulatory network.
- Paper: [https://www.cell.com/cell/fulltext/S0092-8674(26](https://www.cell.com/cell/fulltext/S0092-8674(26)
- Code: [https://github.com/theislab/regvelo](https://github.com/theislab/regvelo)
- Code: [https://github.com/theislab/regvelo_reproducibility](https://github.com/theislab/regvelo_reproducibility)
- Website: [https://figshare.com/account/home#/projects/226860](https://figshare.com/account/home#/projects/226860)
- Website: [https://research.stowers.org/compbio/ucsc_cellbrowser/](https://research.stowers.org/compbio/ucsc_cellbrowser/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7483164060721586177](https://www.linkedin.com/feed/update/urn:li:share:7483164060721586177)

#### RNA Velocity Benchmarking Framework
RNA Velocity Benchmarking Framework is a systematic, extensible suite to evaluate and compare RNA velocity methods across biological contexts.
- Paper: [https://doi.org/10.1371/journal.pcbi.1014303](https://doi.org/10.1371/journal.pcbi.1014303)
- Code: [https://github.com/czbiohub-sf/comparison-RNAVelo](https://github.com/czbiohub-sf/comparison-RNAVelo)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7479608379993374721](https://www.linkedin.com/feed/update/urn:li:share:7479608379993374721)

#### tidesurf
tidesurf is a Python command-line tool for accurate spliced, unspliced, and ambiguous quantification from 10x Genomics/Cell Ranger data.
- Paper: [https://doi.org/10.1371/journal.pone.0355867](https://doi.org/10.1371/journal.pone.0355867)
- Paper: [https://doi.org/10.5281/zenodo.19096002](https://doi.org/10.5281/zenodo.19096002)
- Code: [https://github.com/janschleicher/tidesurf](https://github.com/janschleicher/tidesurf)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7508918874118168576](https://www.linkedin.com/feed/update/urn:li:share:7508918874118168576)

#### TSvelo
Comprehensive RNA velocity framework modeling gene regulation, transcription, and splicing jointly via an interpretable neural ODE, using TF-target priors and an EM + neural ODE optimization to infer unified pseudotime and regulatory dynamics.
- Paper: [https://elifesciences.org/reviewed-preprints/108950](https://elifesciences.org/reviewed-preprints/108950)
- Code: [https://github.com/lijc0804/TSvelo](https://github.com/lijc0804/TSvelo)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7460698139377934336](https://www.linkedin.com/feed/update/urn:li:share:7460698139377934336)

#### velotest
velotest statistically tests whether low-dimensional single-cell RNA velocity embeddings preserve the direction of high-dimensional velocity vectors.
- Paper: [https://doi.org/10.1038/s41467-026-78669-5](https://doi.org/10.1038/s41467-026-78669-5)
- Code: [https://github.com/mackelab/velocity-hypothesis-test](https://github.com/mackelab/velocity-hypothesis-test)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7536815132958461953](https://www.linkedin.com/feed/update/urn:li:share:7536815132958461953)

### Gene Regulatory Network Inference

#### ADInteractome
ADInteractome analyzes neural-network interaction states from single-nucleus RNA-seq to identify cell-type-specific gene interactions associated with Alzheimer’s disease.
- Paper: [https://doi.org/10.1093/bib/bbag601](https://doi.org/10.1093/bib/bbag601)
- Code: [https://github.com/Evan810828/ADInteractome](https://github.com/Evan810828/ADInteractome)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7535740254620938240](https://www.linkedin.com/feed/update/urn:li:share:7535740254620938240)

#### BRIDGE-GRN
Role-aware bi-tower graph learning framework separating undirected graph-context encoding from role-specific directional decoding to infer directed gene regulatory networks from scRNA-seq, using cross-view contrastive regularization for robustness to noisy supervision.
- Paper: [https://doi.org/10.64898/2026.05.12.724562](https://doi.org/10.64898/2026.05.12.724562)
- Code: Not shared in the bioRxiv paper
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7473017201780981760](https://www.linkedin.com/feed/update/urn:li:share:7473017201780981760)

#### Context-dependent GRNs from Literature with LLMs
BERT-based literature-mining framework that builds quantitative, context-aware gene regulatory networks for disease- and cell-specific modeling.
- Paper: [https://academic.oup.com/bioinformatics/advance-article/doi/10.1093/bioinformatics/btag101/8499661](https://academic.oup.com/bioinformatics/advance-article/doi/10.1093/bioinformatics/btag101/8499661)
- Code: [https://github.com/okadalabipr/context-dependent-GRNs](https://github.com/okadalabipr/context-dependent-GRNs)
- Code: [https://github.com/okadalabipr/BioMathForge](https://github.com/okadalabipr/BioMathForge)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7441883050734555138](https://www.linkedin.com/feed/update/urn:li:share:7441883050734555138)

#### CORNETO
unified framework for knowledge-driven network inference that integrates prior knowledge networks (PKNs) and omics data across multiple samples
- Paper: [https://www.nature.com/articles/s42256-025-01069-9](https://www.nature.com/articles/s42256-025-01069-9)
- Code: [https://github.com/saezlab/corneto](https://github.com/saezlab/corneto)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7364721241091379201](https://www.linkedin.com/feed/update/urn:li:share:7364721241091379201)

#### DeepSCENIC
Interpretable deep-learning framework that combines pretrained sequence-to-function models with single-cell multiome data to infer transcription-factor, regulatory-element and target-gene networks.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.09.18.752607v1.full](https://www.biorxiv.org/content/10.64898/2026.09.18.752607v1.full)
- Code: [https://github.com/aertslab/deepSCENIC](https://github.com/aertslab/deepSCENIC)
- Code: [https://github.com/aertslab/deepSCENIC_analyses](https://github.com/aertslab/deepSCENIC_analyses)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7515453701751435264](https://www.linkedin.com/feed/update/urn:li:ugcPost:7515453701751435264)

#### DynaVelo
DynaVelo uses a generative neural ODE to model joint RNA expression and TF-motif accessibility dynamics in single-cell multiome data, infer regulatory trajectories, and simulate perturbation responses.
- Paper: [https://doi.org/10.1038/s41587-026-03348-1](https://doi.org/10.1038/s41587-026-03348-1)
- Code: [https://github.com/karbalayghareh/DynaVelo](https://github.com/karbalayghareh/DynaVelo)
- Website: [https://doi.org/10.6084/m9.figshare.29169602](https://doi.org/10.6084/m9.figshare.29169602)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7522747635749978112](https://www.linkedin.com/feed/update/urn:li:share:7522747635749978112)

#### Epiregulon
Construct gene regulatory networks and infer transcription factor (TF) activity in single cells by integration of scATAC-seq and scRNA-seq data and incorporation of public bulk TF ChIP-seq data
- Paper: [https://www.nature.com/articles/s41467-025-62252-5](https://www.nature.com/articles/s41467-025-62252-5)
- Code: [https://github.com/xiaosaiyao/epiregulon](https://github.com/xiaosaiyao/epiregulon)
- LinkedIn post:
  - [https://www.linkedin.com/feed/update/urn:li:share:7144252151203102720/](https://www.linkedin.com/feed/update/urn:li:share:7144252151203102720/)
  - [https://www.linkedin.com/feed/update/urn:li:ugcPost:7451167980312489985](https://www.linkedin.com/feed/update/urn:li:ugcPost:7451167980312489985)

#### GP-DHT
Dual-head transformer that predicts single-cell transcription-factor–target links from multi-relational gene–cell graphs using supervised contrastive learning.
- Paper: [https://doi.org/10.1371/journal.pone.0359164](https://doi.org/10.1371/journal.pone.0359164)
- Code: [https://github.com/chromaprim/GP-DHT](https://github.com/chromaprim/GP-DHT)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7525284350964322304](https://www.linkedin.com/feed/update/urn:li:share:7525284350964322304)

#### hdWGCNA
R package for performing weighted gene co-expression network analysis (WGCNA) in high dimensional transcriptomics data such as single-cell RNA-seq or spatial transcriptomics
- Paper: [https://www.cell.com/cell-reports-methods/fulltext/S2667-2375(23)00127-3](https://www.cell.com/cell-reports-methods/fulltext/S2667-2375(23)00127-3)
- Code: [https://smorabit.github.io/hdWGCNA/index.html](https://smorabit.github.io/hdWGCNA/index.html)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7141805780135034880/](https://www.linkedin.com/feed/update/urn:li:share:7141805780135034880/)

#### PSGRN
Semi-supervised self-training framework for gene regulatory network inference from single-cell perturbational data, using correlation-based pseudoannotations refined by a LightGBM classifier on integrated interventional/observational Perturb-seq data.
- Paper: [https://www.science.org/doi/10.1126/sciadv.aeb3376](https://www.science.org/doi/10.1126/sciadv.aeb3376)
- Code: [https://github.com/Guanlab/PSGRN](https://github.com/Guanlab/PSGRN)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7465771565876461569](https://www.linkedin.com/feed/update/urn:li:share:7465771565876461569)

#### RegVelo
RegVelo is a Bayesian deep generative model that jointly infers single-cell splicing dynamics, gene-wise latent times, and a gene regulatory network.
- Paper: [https://www.cell.com/cell/fulltext/S0092-8674(26](https://www.cell.com/cell/fulltext/S0092-8674(26)
- Code: [https://github.com/theislab/regvelo](https://github.com/theislab/regvelo)
- Code: [https://github.com/theislab/regvelo_reproducibility](https://github.com/theislab/regvelo_reproducibility)
- Website: [https://figshare.com/account/home#/projects/226860](https://figshare.com/account/home#/projects/226860)
- Website: [https://research.stowers.org/compbio/ucsc_cellbrowser/](https://research.stowers.org/compbio/ucsc_cellbrowser/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7483164060721586177](https://www.linkedin.com/feed/update/urn:li:share:7483164060721586177)

#### scMORE
Network-based polygenic enrichment method that integrates single-cell transcriptomes, chromatin accessibility, and GWAS summary statistics to identify cell type-specific TF-enhancer-target eRegulons relevant to complex traits and diseases.
- Code: [https://github.com/mayunlong89/scMORE](https://github.com/mayunlong89/scMORE)
- Code: [https://github.com/mayunlong89/scMORE_reproduce](https://github.com/mayunlong89/scMORE_reproduce)
- Paper: [https://doi.org/10.1038/s43587-025-01027-5](https://doi.org/10.1038/s43587-025-01027-5)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7427756974018052096](https://www.linkedin.com/feed/update/urn:li:ugcPost:7427756974018052096)

#### SHARE-Topic
SHARE-Topic is a Bayesian Hierarchical model and used to infer gene-region interactions from single-cell multi-omics data. SHARE-Topic provides latent representations for cells, genes, and accessible chromatin regions.
- Paper: [https://link.springer.com/article/10.1186/s13059-024-03180-3](https://link.springer.com/article/10.1186/s13059-024-03180-3)
- Code: [https://github.com/Nour899/SHARE-Topic](https://github.com/Nour899/SHARE-Topic)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7172903947362254848/](https://www.linkedin.com/feed/update/urn:li:share:7172903947362254848/)

### Cell–Cell Communication

#### CellChat
infers and analyzes cell-cell communication networks from single-cell RNA-sequencing (scRNA-seq) data within an easily interpretable framework. V2 includes direct incorporation of spatial locations of cells, if available, to infer spatially proximal cell-cell communication
- Paper: [https://www.nature.com/articles/s41596-024-01045-4](https://www.nature.com/articles/s41596-024-01045-4)
- Code: [https://github.com/jinworks/CellChat](https://github.com/jinworks/CellChat)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7132624063792857089/](https://www.linkedin.com/feed/update/urn:li:share:7132624063792857089/)

#### CellPhoneDB
Publicly available repository of HUMAN curated receptors, ligands and their interactions paired with a tool to interrogate your own single-cell transcriptomics data (or even bulk transcriptomics data if your samples represent pure populations!)
- Paper: [https://arxiv.org/abs/2311.04567](https://arxiv.org/abs/2311.04567)
- Code: [https://github.com/ventolab/CellphoneDB](https://github.com/ventolab/CellphoneDB)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7133436641745981442/](https://www.linkedin.com/feed/update/urn:li:share:7133436641745981442/)

#### dominoSignal
R/Bioconductor package for cell-cell communication inference and statistical testing of differential cellular signaling.
- Paper: [https://academic.oup.com/bioinformatics/advance-article/doi/10.1093/bioinformatics/btag089/8499660](https://academic.oup.com/bioinformatics/advance-article/doi/10.1093/bioinformatics/btag089/8499660)
- Code: [https://www.bioconductor.org/packages/release/bioc/html/dominoSignal.html](https://www.bioconductor.org/packages/release/bioc/html/dominoSignal.html)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7441167104097181696](https://www.linkedin.com/feed/update/urn:li:share:7441167104097181696)

#### GraphComm
Powerful graph-based deep learning framework to uncover cell–cell communication (CCC) in single-cell data.
- Paper: [https://www.nature.com/articles/s41598-025-20812-1](https://www.nature.com/articles/s41598-025-20812-1)
- Code: [https://github.com/bhklab/GraphComm](https://github.com/bhklab/GraphComm)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7394375765917601792](https://www.linkedin.com/feed/update/urn:li:share:7394375765917601792)

#### MEBOCOST
Computational method combining single-cell RNA sequencing and metabolic flux balance analysis to detect metabolite-mediated cell-cell communication.
- Paper: [https://academic.oup.com/nar/article/53/12/gkaf569/8174779](https://academic.oup.com/nar/article/53/12/gkaf569/8174779)
- Code: [https://github.com/kaifuchenlab/MEBOCOST](https://github.com/kaifuchenlab/MEBOCOST)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7431736189587460097](https://www.linkedin.com/feed/update/urn:li:ugcPost:7431736189587460097)

#### Benchmarks for Single-Cell Cell-Cell Interaction Tools
The field of single-cell biology is rapidly evolving, and with it, the need for effective computational tools to infer cell-cell communication. Three recent papers provide a comprehensive evaluation of various tools and methods, underscoring the critical role of resource and method selection in predicting intercellular interactions. These studies are pivotal for biologists, bioinformaticians, and.
- Paper: [https://pmc.ncbi.nlm.nih.gov/articles/PMC9184522/](https://pmc.ncbi.nlm.nih.gov/articles/PMC9184522/)
- Paper: [https://academic.oup.com/bfg/article/21/5/339/6640320](https://academic.oup.com/bfg/article/21/5/339/6640320)
- Paper: [https://link.springer.com/article/10.1186/s13059-022-02783-y](https://link.springer.com/article/10.1186/s13059-022-02783-y)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7140234146957758465/](https://www.linkedin.com/feed/update/urn:li:share:7140234146957758465/)

#### STACCato
Supervised Tensor Analysis tool for Cell-cell Communication using scRNA-seq, employing supervised tensor decomposition to estimate condition effects on CCC while adjusting for confounders.
- Paper: [https://www.cell.com/ajhg/fulltext/S0002-9297(26)00192-8](https://www.cell.com/ajhg/fulltext/S0002-9297(26)00192-8)
- Code: [https://github.com/daiqile96/STACCato](https://github.com/daiqile96/STACCato)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7153733369262964738/](https://www.linkedin.com/feed/update/urn:li:share:7153733369262964738/)

#### Tensor-cell2cell v2
Non-negative coupled tensor component analysis framework to jointly analyze protein- and metabolite-mediated cell-cell communication over time.
- Paper: [https://doi.org/10.1093/bioinformatics/btaf667](https://academic.oup.com/bioinformatics/article/42/2/btaf667/8493203)
- Code: [https://github.com/earmingol/cell2cell](https://github.com/earmingol/cell2cell)
- Code: [https://cell2cell.readthedocs.io](https://cell2cell.readthedocs.io)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7448706672543453184](https://www.linkedin.com/feed/update/urn:li:share:7448706672543453184)

### Functional Enrichment & Pathway Analysis

#### escape
Escape is a R package designed for Easy Single-cell Gene Set Enrichment Analysis.
- Paper: [https://www.nature.com/articles/s42003-020-01625-6](https://www.nature.com/articles/s42003-020-01625-6)
- Code: [https://www.borch.dev/uploads/screpertoire/articles/running_escape](https://www.borch.dev/uploads/screpertoire/articles/running_escape)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7190011169988898816/](https://www.linkedin.com/feed/update/urn:li:share:7190011169988898816/)

#### Gene Program Dictionary (GPD)
Organism-level reference of consensus human gene programs annotated with hub genes, built by integrating hundreds of single-cell networks; resolves marker programs for rare and endothelial cell types and links programs to disease via GWAS enrichment.
- Paper: [https://www.biorxiv.org/content/10.1101/2025.10.29.685322v2](https://www.biorxiv.org/content/10.1101/2025.10.29.685322v2)
- Code: [https://github.com/MaShisongLab/GeneProgramDictionary](https://github.com/MaShisongLab/GeneProgramDictionary)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7461851374541111296](https://www.linkedin.com/feed/update/urn:li:ugcPost:7461851374541111296)

#### PathwayBench
Benchmark framework and decision-support app comparing pseudobulk single-cell pathway activity scoring methods by biological relevance and robustness.
- Paper: [https://link.springer.com/article/10.1186/s12859-026-06632-8](https://link.springer.com/article/10.1186/s12859-026-06632-8)
- Code: [https://github.com/FADHLyemen/PathwayBench](https://github.com/FADHLyemen/PathwayBench)
- Website: [https://pathwaybench-xrdxczzdpeahvcinxwbrcq.streamlit.app](https://pathwaybench-xrdxczzdpeahvcinxwbrcq.streamlit.app)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7539693799363497985](https://www.linkedin.com/feed/update/urn:li:share:7539693799363497985)

#### scImmuneCo
scImmuneCo is a reference atlas of cell-type-specific co-expression modules for decoding immune responses from single-cell and bulk RNA-seq.
- Paper: [https://academic.oup.com/bib/article/27/4/bbag366/8726034](https://academic.oup.com/bib/article/27/4/bbag366/8726034)
- Code: [https://github.com/FrankQYW/scImmuneCo_R](https://github.com/FrankQYW/scImmuneCo_R)
- Website: [http://www.scimmuneco.site/](http://www.scimmuneco.site/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7504438994433368064](https://www.linkedin.com/feed/update/urn:li:share:7504438994433368064)

#### Seqtometry
Single-cell analysis approach scoring multi-gene signatures via a relative gene-expression scale for competitive scoring, describing biological processes beyond individual marker genes.
- Paper: [https://www.sciencedirect.com/science/article/pii/S2405471223003599](https://www.sciencedirect.com/science/article/pii/S2405471223003599)
- Code: [https://github.com/HawigerLab/Seqtometry](https://github.com/HawigerLab/Seqtometry)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7158806423961845760/](https://www.linkedin.com/feed/update/urn:li:share:7158806423961845760/)

#### Spectra
Tool designed to transform gene expression data into comprehensible gene programs, enhancing our understanding of cellular processes and their responses to various stimuli.
- Paper: [https://www.nature.com/articles/s41587-023-01940-3](https://www.nature.com/articles/s41587-023-01940-3)
- Code: [https://github.com/dpeerlab/spectra](https://github.com/dpeerlab/spectra)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7130510002187845632/](https://www.linkedin.com/feed/update/urn:li:share:7130510002187845632/)

### Multimodal Integration

#### APOLLO
Autoencoder-based framework with a partially overlapping latent space that disentangles shared and modality-specific information across single-cell modalities.
- Paper: [https://www.nature.com/articles/s43588-025-00948-w](https://www.nature.com/articles/s43588-025-00948-w)
- Code: [https://github.com/uhler-lab/APOLLO/](https://github.com/uhler-lab/APOLLO/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7442592977295749122](https://www.linkedin.com/feed/update/urn:li:share:7442592977295749122)

#### DRVI
DRVI is an unsupervised generative model that learns interpretable nonlinear latent factors from single-cell count data.
- Paper: [https://doi.org/10.1101/2024.11.06.622266](https://doi.org/10.1101/2024.11.06.622266)
- Code: [http://github.com/theislab/drvi](http://github.com/theislab/drvi)
- Code: [http://github.com/theislab/drvi_reproducibility](http://github.com/theislab/drvi_reproducibility)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7488944399272411136](https://www.linkedin.com/feed/update/urn:li:share:7488944399272411136)

#### DynaVelo
DynaVelo uses a generative neural ODE to model joint RNA expression and TF-motif accessibility dynamics in single-cell multiome data, infer regulatory trajectories, and simulate perturbation responses.
- Paper: [https://doi.org/10.1038/s41587-026-03348-1](https://doi.org/10.1038/s41587-026-03348-1)
- Code: [https://github.com/karbalayghareh/DynaVelo](https://github.com/karbalayghareh/DynaVelo)
- Website: [https://doi.org/10.6084/m9.figshare.29169602](https://doi.org/10.6084/m9.figshare.29169602)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7522747635749978112](https://www.linkedin.com/feed/update/urn:li:share:7522747635749978112)

#### HoloCell
HoloCell is a unified generative foundation model for holistic single-cell modeling across epigenomics, transcriptomics, and proteomics.
- Paper: [https://doi.org/10.64898/2026.06.07.730684](https://doi.org/10.64898/2026.06.07.730684)
- Code: [https://github.com/bjzgcai/HoloCell](https://github.com/bjzgcai/HoloCell)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7489755256004784128](https://www.linkedin.com/feed/update/urn:li:ugcPost:7489755256004784128)

#### MIRACLE
MIRACLE is a continual learning framework that incrementally integrates single-cell multimodal mosaic data while removing batch effects and preserving biological variation.
- Paper: [https://doi.org/10.1038/s43588-026-01030-9](https://doi.org/10.1038/s43588-026-01030-9)
- Paper: [https://doi.org/10.5281/zenodo.20744271](https://doi.org/10.5281/zenodo.20744271)
- Code: [https://github.com/sc-miracle/miracle](https://github.com/sc-miracle/miracle)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7503457784068255745](https://www.linkedin.com/feed/update/urn:li:share:7503457784068255745)

#### MultiTME
MultiTME is a multimodal, cycle-consistent deep generative framework that integrates heterogeneous, unpaired spatial and single-cell datasets into a shared latent representation.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.05.25.727736v1](https://www.biorxiv.org/content/10.64898/2026.05.25.727736v1)
- Code: [https://github.com/tansey-lab/multitme](https://github.com/tansey-lab/multitme)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7480991923252465664](https://www.linkedin.com/feed/update/urn:li:ugcPost:7480991923252465664)

#### multiVIB
Unified probabilistic contrastive learning framework for atlas-scale integration of single-cell multi-omics, using a shared probabilistic encoder with modality-specific translators to support horizontal, vertical, and mosaic integration across studies and species without changing architecture.
- Paper: [https://www.biorxiv.org/content/10.1101/2025.11.29.691308v2](https://www.biorxiv.org/content/10.1101/2025.11.29.691308v2)
- Code: [https://github.com/broadinstitute/multiVIB](https://github.com/broadinstitute/multiVIB)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7474534957273526272](https://www.linkedin.com/feed/update/urn:li:ugcPost:7474534957273526272)

#### Palette
Palette is a flexible and interpretable framework for mosaic integration of single-cell multimodal data.
- Paper: [https://doi.org/10.1038/s41467-026-72933-4](https://doi.org/10.1038/s41467-026-72933-4)
- Paper: [https://doi.org/10.5281/zenodo.18045027](https://doi.org/10.5281/zenodo.18045027)
- Code: [https://github.com/qiongyusheng/Palette](https://github.com/qiongyusheng/Palette)
- Code: [https://github.com/qiongyusheng/Palette_reproducibility](https://github.com/qiongyusheng/Palette_reproducibility)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7480256154871345152](https://www.linkedin.com/feed/update/urn:li:share:7480256154871345152)

#### scConcept
Transformer-based contrastive learning framework for technology-agnostic single-cell embeddings that directly optimizes biologically meaningful cell representations.
- Paper: [https://www.biorxiv.org/content/10.1101/2025.10.14.682419v1](https://www.biorxiv.org/content/10.1101/2025.10.14.682419v1)
- Code: [https://github.com/theislab/scConcept](https://github.com/theislab/scConcept)
- LinkedIn posts:
  - [https://www.linkedin.com/feed/update/urn:li:share:7411331989456175105](https://www.linkedin.com/feed/update/urn:li:share:7411331989456175105)
  - [https://www.linkedin.com/feed/update/urn:li:share:7399447314400141312](https://www.linkedin.com/feed/update/urn:li:share:7399447314400141312)

#### scCross
Tool for modality alignment in single-cell multi-omics data, simulation of multiomics data, and in-depth in-silico cellular perturbations.
- Paper: [https://link.springer.com/article/10.1186/s13059-024-03338-z](https://link.springer.com/article/10.1186/s13059-024-03338-z)
- Code: [https://github.com/mcgilldinglab/scCross](https://github.com/mcgilldinglab/scCross)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7138515603329376256/](https://www.linkedin.com/feed/update/urn:li:share:7138515603329376256/)

#### scDAU
scDAU is a disentangled representation learning method for bidirectional cross-modal translation between single-cell RNA and ATAC data.
- Paper: [https://doi.org/10.1093/bioinformatics/btag610](https://doi.org/10.1093/bioinformatics/btag610)
- Code: [https://github.com/zhyu-lab/scdau](https://github.com/zhyu-lab/scdau)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7505994503112232960](https://www.linkedin.com/feed/update/urn:li:share:7505994503112232960)

#### scDisent
scDisent is a generative framework that disentangles expression-associated and regulation-associated latent factors and links them via a sparse directed regulatory mapping.
- Paper: [https://doi.org/10.64898/2026.04.12.717909](https://doi.org/10.64898/2026.04.12.717909)
- Code: [https://github.com/xiguoren/scDisent](https://github.com/xiguoren/scDisent)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7478090635095281664](https://www.linkedin.com/feed/update/urn:li:share:7478090635095281664)

#### scMVAF
scMVAF is a multi-view adaptive fusion clustering framework for single-cell RNA-seq.
- Paper: [https://academic.oup.com/bib/article/27/3/bbaf169/8698827?login=true](https://academic.oup.com/bib/article/27/3/bbaf169/8698827?login=true)
- Code: [https://github.com/LQXLE/scMVAF/](https://github.com/LQXLE/scMVAF/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7481608557478526976](https://www.linkedin.com/feed/update/urn:li:share:7481608557478526976)

#### scSAGA
Geometry-preserving, scalable, memory-efficient method for integrating multimodal single-cell data using sampled Gromov-Wasserstein optimal transport.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.03.26.714573v1](https://www.biorxiv.org/content/10.64898/2026.03.26.714573v1)
- Code: [https://github.com/AluruLab/scSAGA](https://github.com/AluruLab/scSAGA)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7455624776494231553](https://www.linkedin.com/feed/update/urn:li:share:7455624776494231553)

#### SHARE-Topic
SHARE-Topic is a Bayesian Hierarchical model and used to infer gene-region interactions from single-cell multi-omics data. SHARE-Topic provides latent representations for cells, genes, and accessible chromatin regions.
- Paper: [https://link.springer.com/article/10.1186/s13059-024-03180-3](https://link.springer.com/article/10.1186/s13059-024-03180-3)
- Code: [https://github.com/Nour899/SHARE-Topic](https://github.com/Nour899/SHARE-Topic)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7172903947362254848/](https://www.linkedin.com/feed/update/urn:li:share:7172903947362254848/)

#### SLIDE
Data-distribution-free approach to analyze high-dimensional multiomic datasets and uncover latent factors that drive the outcome of interest
- Paper: [https://www.nature.com/articles/s41592-024-02175-z](https://www.nature.com/articles/s41592-024-02175-z)
- Code: [https://github.com/jishnu-lab/SLIDE](https://github.com/jishnu-lab/SLIDE)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7176845297245896705/](https://www.linkedin.com/feed/update/urn:li:share:7176845297245896705/)

#### Temporal Multi-Omics
Temporal Multi-Omics is a transformer-based framework that learns signed, cell-state-conditional regulatory lags between chromatin accessibility (ATAC) and gene expression (RNA) using asymmetric cross-modal attention.
- Paper: [https://doi.org/10.64898/2026.06.08.730880](https://doi.org/10.64898/2026.06.08.730880)
- Code: [https://github.com/phabel-LD/TemporalMultiOmics](https://github.com/phabel-LD/TemporalMultiOmics)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7492291954593017856](https://www.linkedin.com/feed/update/urn:li:share:7492291954593017856)

#### UniVI
UniVI is a mixture-of-experts beta-variational autoencoder that integrates multimodal single-cell data into a unified latent space while preserving modality-specific structure.
- Paper: [https://genome.cshlp.org/content/early/2026/09/15/gr281431125](https://genome.cshlp.org/content/early/2026/09/15/gr281431125)
- Code: [https://github.com/Ashford-A/UniVI](https://github.com/Ashford-A/UniVI)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7512585675737780225](https://www.linkedin.com/feed/update/urn:li:share:7512585675737780225)

### Simulation & Benchmarking

#### AtlasCompleteness
Simulation-based framework that uses Chao2 richness estimation to assess single-cell atlas completeness and sampling sufficiency.
- Paper: [https://doi.org/10.1038/s41467-026-78221-5](https://doi.org/10.1038/s41467-026-78221-5)
- Code: [https://github.com/mitroe/AtlasCompleteness/](https://github.com/mitroe/AtlasCompleteness/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7530357783443996672](https://www.linkedin.com/feed/update/urn:li:ugcPost:7530357783443996672)

#### DANCE
Automated preprocessing recommendation platform, support deep learning models for large-scale analysis of single-cell gene expression data, and establish a benchmark platform for computational methods in single-cell analysis.
- Paper: [https://link.springer.com/article/10.1186/s13059-024-03211-z](https://link.springer.com/article/10.1186/s13059-024-03211-z)
- Code: [https://github.com/OmicsML/dance](https://github.com/OmicsML/dance)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7182756617635938304/](https://www.linkedin.com/feed/update/urn:li:share:7182756617635938304/)

#### Dynamic Range Fraction (DRF)
Calibration framework that evaluates whether metrics for single-cell perturbation-model benchmarks distinguish positive and negative controls.
- Paper: [https://doi.org/10.1038/s41587-026-03307-w](https://doi.org/10.1038/s41587-026-03307-w)
- Code: [https://github.com/shiftbioscience/Perturbation-Models-Outperform-Baselines](https://github.com/shiftbioscience/Perturbation-Models-Outperform-Baselines)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7525593395281473536](https://www.linkedin.com/feed/update/urn:li:ugcPost:7525593395281473536)

#### GARAGE
A graph-attentive GAN that generates synthetic scRNA-seq data seeded from high-attention cells to augment rare populations.
- Paper: [https://doi.org/10.1371/journal.pcbi.1014601](https://doi.org/10.1371/journal.pcbi.1014601)
- Code: [https://github.com/RitwikGanguly/GARAGE](https://github.com/RitwikGanguly/GARAGE)
- Website: [https://garage-docs.readthedocs.io/en/latest/](https://garage-docs.readthedocs.io/en/latest/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7519384989860339713](https://www.linkedin.com/feed/update/urn:li:ugcPost:7519384989860339713)

#### PathwayBench
Benchmark framework and decision-support app comparing pseudobulk single-cell pathway activity scoring methods by biological relevance and robustness.
- Paper: [https://link.springer.com/article/10.1186/s12859-026-06632-8](https://link.springer.com/article/10.1186/s12859-026-06632-8)
- Code: [https://github.com/FADHLyemen/PathwayBench](https://github.com/FADHLyemen/PathwayBench)
- Website: [https://pathwaybench-xrdxczzdpeahvcinxwbrcq.streamlit.app](https://pathwaybench-xrdxczzdpeahvcinxwbrcq.streamlit.app)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7539693799363497985](https://www.linkedin.com/feed/update/urn:li:share:7539693799363497985)

#### ReconEval
ReconEval is a benchmark framework to systematically evaluate how well different single-cell latent representations support reconstruction of gene expression, including after latent-space perturbation modeling.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.06.15.731445v1](https://www.biorxiv.org/content/10.64898/2026.06.15.731445v1)
- Code: [https://github.com/theislab/ReconEval](https://github.com/theislab/ReconEval)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7492600999853924352](https://www.linkedin.com/feed/update/urn:li:ugcPost:7492600999853924352)

#### rescueSim
R package simulating paired and longitudinal scRNA-seq data using a gamma-Poisson framework that captures between-sample and between-subject variability.
- Paper: [https://academic.oup.com/bioinformatics/article/41/8/btaf442/8234490](https://academic.oup.com/bioinformatics/article/41/8/btaf442/8234490)
- Code: [https://github.com/ewynn610/rescueSim](https://github.com/ewynn610/rescueSim)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7408795276062281728](https://www.linkedin.com/feed/update/urn:li:share:7408795276062281728)

#### RNA Velocity Benchmarking Framework
RNA Velocity Benchmarking Framework is a systematic, extensible suite to evaluate and compare RNA velocity methods across biological contexts.
- Paper: [https://doi.org/10.1371/journal.pcbi.1014303](https://doi.org/10.1371/journal.pcbi.1014303)
- Code: [https://github.com/czbiohub-sf/comparison-RNAVelo](https://github.com/czbiohub-sf/comparison-RNAVelo)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7479608379993374721](https://www.linkedin.com/feed/update/urn:li:share:7479608379993374721)

#### scCross
Tool for modality alignment in single-cell multi-omics data, simulation of multiomics data, and in-depth in-silico cellular perturbations.
- Paper: [https://link.springer.com/article/10.1186/s13059-024-03338-z](https://link.springer.com/article/10.1186/s13059-024-03338-z)
- Code: [https://github.com/mcgilldinglab/scCross](https://github.com/mcgilldinglab/scCross)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7138515603329376256/](https://www.linkedin.com/feed/update/urn:li:share:7138515603329376256/)

#### scDesignPop
Reference-based statistical simulator designed to generate realistic population-scale single-cell RNA-seq data with explicit genetic (eQTL) effects.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.02.23.707578v1](https://www.biorxiv.org/content/10.64898/2026.02.23.707578v1)
- Code: [https://github.com/chrisycd/scDesignPop](https://github.com/chrisycd/scDesignPop)
- Website: [https://chrisycd.github.io/scDesignPop/docs/index.html](https://chrisycd.github.io/scDesignPop/docs/index.html)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7439704199371718656](https://www.linkedin.com/feed/update/urn:li:share:7439704199371718656)

#### scKenver
scKenver is a containerized Nextflow benchmarking workflow for long-read single-cell and spatial RNA-seq tools.
- Paper: [https://doi.org/10.1093/nargab/lqag070](https://doi.org/10.1093/nargab/lqag070)
- Code: [https://github.com/alihamraoui/scKenver](https://github.com/alihamraoui/scKenver)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7503822386312601601](https://www.linkedin.com/feed/update/urn:li:share:7503822386312601601)

#### scLDM
Powerful framework for generating and modeling single-cell gene expression data.
- Paper: [https://arxiv.org/abs/2511.02986v1](https://arxiv.org/abs/2511.02986v1)
- Code: [https://github.com/czi-ai/scLDM](https://github.com/czi-ai/scLDM)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7396473587702059009](https://www.linkedin.com/feed/update/urn:li:share:7396473587702059009)

#### scReadSim
Read, UMI count and open chromatin region simulator for scRNA-seq and scATAC-seq.
- Paper: [https://www.nature.com/articles/s41467-023-43162-w](https://www.nature.com/articles/s41467-023-43162-w)
- Code: [https://github.com/JSB-UCLA/scReadSim](https://github.com/JSB-UCLA/scReadSim)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7134464156782538753/](https://www.linkedin.com/feed/update/urn:li:share:7134464156782538753/)

#### scSemiProfiler
Combines deep generative models and active learning to economically generate single-cell data for biological studies. Two modes: Bulk Deconvolution & Semi-profile a Cohort
- Paper: [https://www.nature.com/articles/s41467-024-50150-1](https://www.nature.com/articles/s41467-024-50150-1)
- Code: [https://github.com/mcgilldinglab/scSemiProfiler](https://github.com/mcgilldinglab/scSemiProfiler)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7138120241938698240/](https://www.linkedin.com/feed/update/urn:li:share:7138120241938698240/)

#### scTab
Single-cell corpus and benchmarking resource for testing how pretraining dataset size and diversity affect foundation-model performance.
- Paper: [https://www.nature.com/articles/s41592-026-03120-y](https://www.nature.com/articles/s41592-026-03120-y)
- Code: [https://github.com/microsoft/scFM-dataselection](https://github.com/microsoft/scFM-dataselection)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7526668045889748993](https://www.linkedin.com/feed/update/urn:li:ugcPost:7526668045889748993)

### Visualization & Interactive Exploration

#### Bonsai
Bayesian tree-based method that models high-dimensional single-cell data to infer developmental trajectories while preserving pairwise distances for visualization.
- Paper: [https://doi.org/10.1038/s41587-026-03220-2](https://doi.org/10.1038/s41587-026-03220-2)
- Website: [https://bonsai.unibas.ch](https://bonsai.unibas.ch)
- Website: [https://doi.org/10.5281/zenodo.20370956](https://doi.org/10.5281/zenodo.20370956)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7528840043138916352](https://www.linkedin.com/feed/update/urn:li:ugcPost:7528840043138916352)

#### MultiModalGraphics
R package for graphical integration of multi-omics datasets, embedding p-values, q-values, fold-changes and feature counts directly into heatmaps and volcano plots.
- Paper: [https://link.springer.com/article/10.1186/s12859-025-06265-3](https://link.springer.com/article/10.1186/s12859-025-06265-3)
- Code: [https://github.com/famanalytics0/MultiModalGraphics](https://github.com/famanalytics0/MultiModalGraphics)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7404082802389831680](https://www.linkedin.com/feed/update/urn:li:share:7404082802389831680)

#### NeMO Analytics
Cell-biologist‑friendly platform aggregating curated neocortical transcriptomic and multiomic datasets with interactive visualization and projection tools.
- Paper: [https://www.nature.com/articles/s41593-026-02204-4](https://www.nature.com/articles/s41593-026-02204-4)
- Code: [https://github.com/carlocolantuoni/NeocortexDevelopment_Sonthalia2024/](https://github.com/carlocolantuoni/NeocortexDevelopment_Sonthalia2024/)
- Website: [https://nemoanalytics.org/landing/neocortex](https://nemoanalytics.org/landing/neocortex)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7453704697481424896](https://www.linkedin.com/feed/update/urn:li:ugcPost:7453704697481424896)

#### SCSEQ
SCSEQ is an interactive web-based no-code end-to-end single-cell RNA-seq analysis platform.
- Paper: [https://academic.oup.com/gigascience/article/doi/10.1093/gigascience/giag029/8667724?login=false](https://academic.oup.com/gigascience/article/doi/10.1093/gigascience/giag029/8667724?login=false)
- Code: [https://github.com/knight-spc/SCSEQ](https://github.com/knight-spc/SCSEQ)
- Website: [https://scseq.com.cn/](https://scseq.com.cn/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7482145095543144448](https://www.linkedin.com/feed/update/urn:li:ugcPost:7482145095543144448)

#### scSNViz
Exploring and visualizing expressed single-nucleotide variants from cell-barcoded scRNA-seq data.
- Paper: [https://doi.org/10.1093/bioinformatics/btag023](https://doi.org/10.1093/bioinformatics/btag023)
- Code: [https://github.com/HorvathLab/scSNViz](https://github.com/HorvathLab/scSNViz)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7430635328987783169](https://www.linkedin.com/feed/update/urn:li:share:7430635328987783169)

### Immune Cell Identification & Immune Repertoire

#### Automatic T-Cell Annotation
Annotation of T-cells with *CellAnnoTator (*CAT/starCAT) and its T-cell catalog (TCAT).
- Paper: [https://www.nature.com/articles/s41592-025-02793-1](https://www.nature.com/articles/s41592-025-02793-1)
- Code: [https://github.com/immunogenomics/starCAT](https://github.com/immunogenomics/starCAT)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7388277135049711616](https://www.linkedin.com/feed/update/urn:li:share:7388277135049711616)

#### Immunopipe
Integrative analysis for single-cell RNA sequencing and single-cell TCR/BCR sequencing data
- Paper: [https://academic.oup.com/nargab/article/7/2/lqaf063/8136476](https://academic.oup.com/nargab/article/7/2/lqaf063/8136476)
- Code: [https://github.com/pwwang/immunopipe](https://github.com/pwwang/immunopipe)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7364727696360169474](https://www.linkedin.com/feed/update/urn:li:share:7364727696360169474)

#### nf-core/airrflow
End-to-end Nextflow workflow for bulk and single-cell Adaptive Immune Receptor Repertoire sequencing (AIRR-seq), integrating the Immcantation framework for BCR/TCR analysis at scale.
- Paper: [https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1012265](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1012265)
- Code: [https://nf-co.re/airrflow/3.2.0](https://nf-co.re/airrflow/3.2.0)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7173639290957021184/](https://www.linkedin.com/feed/update/urn:li:share:7173639290957021184/)

#### predictTCR
Ientify tumor-reactive T cell receptors (TCRs) directly from single-cell RNA sequencing data.
- Paper: [https://www.nature.com/articles/s41587-024-02161-y](https://www.nature.com/articles/s41587-024-02161-y)
- Code: [https://zenodo.org/records/8059129](https://zenodo.org/records/8059129)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7195433399287746560/](https://www.linkedin.com/feed/update/urn:li:share:7195433399287746560/)

#### ProjecTILs
Computational method to project scRNA-seq data into reference single-cell atlases, enabling their direct comparison in a stable, annotated system of coordinates.
- Paper: [https://www.nature.com/articles/s41467-021-23324-4](https://www.nature.com/articles/s41467-021-23324-4)
- Code: [https://github.com/carmonalab/ProjecTILs](https://github.com/carmonalab/ProjecTILs)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7388290339394027522](https://www.linkedin.com/feed/update/urn:li:share:7388290339394027522)

#### SCAHN
SCAHN is an integrated atlas of human neutrophil single-cell states across tissues and diseases that provides state signatures for identifying neutrophil populations and relating them to clinical outcomes.
- Paper: [https://doi.org/10.1038/s41590-026-02671-8](https://doi.org/10.1038/s41590-026-02671-8)
- Code: [https://github.com/Khatri-Lab/SCAHN](https://github.com/Khatri-Lab/SCAHN)
- Website: [https://scahn.khatrilab.org/](https://scahn.khatrilab.org/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7524473520425369602](https://www.linkedin.com/feed/update/urn:li:ugcPost:7524473520425369602)

#### scImmuneCo
scImmuneCo is a reference atlas of cell-type-specific co-expression modules for decoding immune responses from single-cell and bulk RNA-seq.
- Paper: [https://academic.oup.com/bib/article/27/4/bbag366/8726034](https://academic.oup.com/bib/article/27/4/bbag366/8726034)
- Code: [https://github.com/FrankQYW/scImmuneCo_R](https://github.com/FrankQYW/scImmuneCo_R)
- Website: [http://www.scimmuneco.site/](http://www.scimmuneco.site/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7504438994433368064](https://www.linkedin.com/feed/update/urn:li:share:7504438994433368064)

#### scNAT
Deep Learning Integration of paired single-cell RNA sequencing (scRNA-seq) and single-cell T cell receptor sequencing (scTCR-seq) data.
- Paper: [https://link.springer.com/article/10.1186/s13059-023-03129-y](https://link.springer.com/article/10.1186/s13059-023-03129-y)
- Code: [https://github.com/biqing-zhu/scNAT](https://github.com/biqing-zhu/scNAT)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7149422472684118016/](https://www.linkedin.com/feed/update/urn:li:share:7149422472684118016/)

#### scXpand
Detect T-cell clonal expansion from single-cell RNA sequencing data without paired TCR sequencing.
- Paper: [https://www.biorxiv.org/content/10.1101/2025.09.14.676069v1](https://www.biorxiv.org/content/10.1101/2025.09.14.676069v1)
- Code: [https://github.com/yizhak-lab-ccg/scXpand](https://github.com/yizhak-lab-ccg/scXpand)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7378846780114767872](https://www.linkedin.com/feed/update/urn:li:share:7378846780114767872)

#### TCR Antigen-Specificity Clustering Benchmark
First independent evaluation of clustering-based approaches for predicting TCR-epitope specificity from receptor sequence similarity.
- Paper: [https://www.sciencedirect.com/science/article/pii/S266711902400003X?via%3Dihub](https://www.sciencedirect.com/science/article/pii/S266711902400003X?via%3Dihub)
- Code: [https://github.com/hudsondan/tcr-scapes](https://github.com/hudsondan/tcr-scapes)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7170683566878515200/](https://www.linkedin.com/feed/update/urn:li:share:7170683566878515200/)

#### TCR-TRANSLATE
Sequence-to-sequence framework that generates antigen-specific TCR CDR3β sequences conditioned on peptide–MHC inputs.
- Paper: [https://doi.org/10.1038/s42256-025-01096-6](https://doi.org/10.1038/s42256-025-01096-6)
- Code: [https://github.com/pirl-unc/tcr_translate](https://github.com/pirl-unc/tcr_translate)
- Website: [https://huggingface.co/dkarthikeyan1/tcrt5_ft_tcrdb](https://huggingface.co/dkarthikeyan1/tcrt5_ft_tcrdb)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7532357966952308736](https://www.linkedin.com/feed/update/urn:li:share:7532357966952308736)

#### TCRscape
Open-source Python toolkit for high-resolution clonotype discovery, integrating full-length TCR sequencing with gene expression and surface protein data, optimized for BD Rhapsody multi-omics.
- Paper: [https://www.frontiersin.org/journals/bioinformatics/articles/10.3389/fbinf.2025.1641491/full](https://www.frontiersin.org/journals/bioinformatics/articles/10.3389/fbinf.2025.1641491/full)
- Code: [https://github.com/Perik-Zavodskii/TCRscape/](https://github.com/Perik-Zavodskii/TCRscape/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7388285544943763456](https://www.linkedin.com/feed/update/urn:li:share:7388285544943763456)

#### TIRTL-seq
Deep, quantitative, scalable and affordable paired αβ TCR repertoire sequencing workflow.
- Paper: [https://www.nature.com/articles/s41592-025-02907-9](https://www.nature.com/articles/s41592-025-02907-9)
- Code: [https://github.com/pogorely/TIRTL](https://github.com/pogorely/TIRTL)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7427372705324113922](https://www.linkedin.com/feed/update/urn:li:ugcPost:7427372705324113922)

#### VDJcraft
Pipeline for comprehensive characterization of V(D)J recombination from long-read transcriptomic sequencing data.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.04.01.715879v1](https://www.biorxiv.org/content/10.64898/2026.04.01.715879v1)
- Code: [https://github.com/kailihu-uab/VDJcraft](https://github.com/kailihu-uab/VDJcraft)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7449815567781363714](https://www.linkedin.com/feed/update/urn:li:share:7449815567781363714)

### Genotyping, CNV & Clonal/Lineage Inference

#### BayesMonSTR
Computational framework for accurate genome-wide detection of mosaic short tandem repeat mutations in single cells.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.02.04.703915v2](https://www.biorxiv.org/content/10.64898/2026.02.04.703915v2)
- Code: [https://github.com/douymLab/BayesMonSTR](https://github.com/douymLab/BayesMonSTR)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7458161426679947264](https://www.linkedin.com/feed/update/urn:li:share:7458161426679947264)

#### Cellector
Computational method to detect rare foreign-genotype cells in single-cell RNA-seq datasets.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.03.26.714571v1](https://www.biorxiv.org/content/10.64898/2026.03.26.714571v1)
- Code: [https://github.com/wheaton5/cellector](https://github.com/wheaton5/cellector)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7458503823406530561](https://www.linkedin.com/feed/update/urn:li:share:7458503823406530561)

#### cellsnp-lite
C/C++ genotyping tool for droplet- and well-based single-cell sequencing data, offering fast, memory-efficient SNP genotyping directly from aligned BAM/SAM/CRAM reads.
- Paper: [https://academic.oup.com/bioinformatics/article/37/23/4569/6272512](https://academic.oup.com/bioinformatics/article/37/23/4569/6272512)
- Code: [https://github.com/single-cell-genetics/cellsnp-lite](https://github.com/single-cell-genetics/cellsnp-lite)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7171100058065563648/](https://www.linkedin.com/feed/update/urn:li:share:7171100058065563648/)

#### Chloris
R package to jointly infer clonal structure and copy-number (CN) states from scRNA-seq
- Paper: [https://academic.oup.com/biometrics/article/81/3/ujaf115/8245167](https://academic.oup.com/biometrics/article/81/3/ujaf115/8245167)
- Code: [https://github.com/pqiao29/Chloris](https://github.com/pqiao29/Chloris)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7378694000037359616](https://www.linkedin.com/feed/update/urn:li:share:7378694000037359616)

#### CluVar
Clustering of variants using autoencoder for inferring cancer subclones from single cell RNA sequencing data
- Paper: [https://academic.oup.com/bib/article/26/6/bbaf603/8324286?login=false](https://academic.oup.com/bib/article/26/6/bbaf603/8324286?login=false)
- Code: [https://github.com/h2w1/CluVar](https://github.com/h2w1/CluVar)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7399012837232218112](https://www.linkedin.com/feed/update/urn:li:share:7399012837232218112)

#### CNV Inference Methods Benchmark
Systematic benchmarking study evaluating five copy-number-variation inference methods on single-cell RNA-seq data.
- Paper: [https://academic.oup.com/pcm/article/8/2/pbaf011/8156794?login=false](https://academic.oup.com/pcm/article/8/2/pbaf011/8156794?login=false)
- Code: [https://github.com/xchen004/CNV_inference_benchmark/tree/main](https://github.com/xchen004/CNV_inference_benchmark/tree/main)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7364732986384171009](https://www.linkedin.com/feed/update/urn:li:share:7364732986384171009)

#### CONGAS+
A Bayesian method to infer copy number clones from single-cell RNA and ATAC sequencing
- Paper: [https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1011557](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1011557)
- Code: [https://caravagnalab.github.io/rcongas/](https://caravagnalab.github.io/rcongas/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7141049840209215489/](https://www.linkedin.com/feed/update/urn:li:share:7141049840209215489/)

#### Echidna
Echidna integrates bulk whole-genome sequencing with single-cell RNA-seq in a Bayesian model to infer cluster-specific copy-number alterations, clonal structure, and gene-dosage effects.
- Paper: [https://doi.org/10.1038/s41592-026-03279-4](https://doi.org/10.1038/s41592-026-03279-4)
- Code: [https://github.com/azizilab/echidna](https://github.com/azizilab/echidna)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7537157089530494978](https://www.linkedin.com/feed/update/urn:li:share:7537157089530494978)

#### GEMLI
Gene Expression Memory-based Lineage Inference: computational pipeline predicting cell lineages from single-cell data without barcoding, using genes with stable expression to trace ancestry.
- Paper: [https://www.nature.com/articles/s41467-024-47158-y](https://www.nature.com/articles/s41467-024-47158-y)
- Code: [https://github.com/UPSUTER/GEMLI](https://github.com/UPSUTER/GEMLI)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7193506323609608193/](https://www.linkedin.com/feed/update/urn:li:share:7193506323609608193/)

#### MitoPerturb-Seq
Single-cell platform combining pooled CRISPR screening with multiome profiling to measure nuclear transcription, chromatin accessibility, gRNAs, mtDNA sequence, copy number and heteroplasmy.
- Code: [https://github.com/JvdAlab/mitoPerturb-Seq](https://github.com/JvdAlab/mitoPerturb-Seq)
- Paper: [https://doi.org/10.1038/s41594-026-01779-7](https://doi.org/10.1038/s41594-026-01779-7)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7452723483534426112](https://www.linkedin.com/feed/update/urn:li:share:7452723483534426112)

#### Monopogen
Call SNPs at at single cell level
- Paper: [Single-nucleotide variant calling in single-cell sequencing data with Monopogen](https://www.nature.com/articles/s41587-023-01873-x)
- Code: [https://github.com/KChen-lab/Monopogen](https://github.com/KChen-lab/Monopogen)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7124354542313324544/](https://www.linkedin.com/feed/update/urn:li:share:7124354542313324544/)

#### Numbat
Haplotype-aware CNV (Copy Number Variation) caller, specifically designed for single-cell and spatial transcriptomics data.
- Paper: [https://www.nature.com/articles/s41587-022-01468-y](https://www.nature.com/articles/s41587-022-01468-y)
- Code: [https://kharchenkolab.github.io/numbat/](https://kharchenkolab.github.io/numbat/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7131929204429864960/](https://www.linkedin.com/feed/update/urn:li:share:7131929204429864960/)

#### scAbsolute
Method to infer ploidy and replication status from shallow single-cell DNA sequencing.
- Paper: [https://link.springer.com/article/10.1186/s13059-024-03204-y](https://link.springer.com/article/10.1186/s13059-024-03204-y)
- Code: [https://github.com/markowetzlab/scDNAseq-workflow](https://github.com/markowetzlab/scDNAseq-workflow)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7180203043362140161/](https://www.linkedin.com/feed/update/urn:li:share:7180203043362140161/)

#### scDeepVariant
scDeepVariant calls germline variants from single-cell and single-nucleus RNA-seq reads using a deep-learning model augmented with population allele frequencies.
- Paper: [https://academic.oup.com/nargab/article/8/4/lqag134/9201563](https://academic.oup.com/nargab/article/8/4/lqag134/9201563)
- Code: [https://github.com/Ilia-Buralkin/scDeepVariant](https://github.com/Ilia-Buralkin/scDeepVariant)
- Website: [https://huggingface.co/StaticMaster/scDeepVariant](https://huggingface.co/StaticMaster/scDeepVariant)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7541152420106637312](https://www.linkedin.com/feed/update/urn:li:share:7541152420106637312)

#### SCITE-RNA
SCITE-RNA is a maximum-likelihood method that uses scRNA-seq SNV read counts to infer tumor single-cell phylogenies and genotypes.
- Paper: [https://doi.org/10.1186/s13059-026-04123-w](https://doi.org/10.1186/s13059-026-04123-w)
- Code: [https://github.com/cbg-ethz/SCITE-RNA](https://github.com/cbg-ethz/SCITE-RNA)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7494292134401904640](https://www.linkedin.com/feed/update/urn:li:share:7494292134401904640)

#### souporcell3
Enhanced genotype-based demultiplexing tool that robustly assigns pooled single-cell RNA-seq profiles to donors at large scale, including datasets with up to 64 donors.
- Paper: [https://doi.org/10.1093/bioinformatics/btag117](https://doi.org/10.1093/bioinformatics/btag117)
- Code: [https://github.com/wheaton5/souporcell](https://github.com/wheaton5/souporcell)
- LinkedIn posts:
  - [https://www.linkedin.com/feed/update/urn:li:ugcPost:7457425719610990592](https://www.linkedin.com/feed/update/urn:li:ugcPost:7457425719610990592)
  - [https://www.linkedin.com/feed/update/urn:li:share:7364699332102574080](https://www.linkedin.com/feed/update/urn:li:share:7364699332102574080)

#### TSniffer
Algorithm for unbiased discovery and regional quantification of ADAR-mediated A-to-I editing from RNA-seq alignments.
- Paper: [https://doi.org/10.1186/s13059-026-03941-2](https://doi.org/10.1186/s13059-026-03941-2)
- Code: [https://github.com/maiher/tsniffer_1.0](https://github.com/maiher/tsniffer_1.0)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7435708626360602624](https://www.linkedin.com/feed/update/urn:li:share:7435708626360602624)

### Allele-Specific Expression

#### ANCHOR
ANCHOR is a haplotype-aware framework for de novo RNA-only variant calling and isoform-resolved allelic quantification from single-cell long-read RNA-seq without requiring a phased genotype.
- Paper: [https://doi.org/10.64898/2026.06.08.730656](https://doi.org/10.64898/2026.06.08.730656)
- Code: [https://github.com/fzc1997/ANCHOR](https://github.com/fzc1997/ANCHOR)
- Code: [https://github.com/fzc1997/ANCHOR-paper](https://github.com/fzc1997/ANCHOR-paper)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7487527567630086144](https://www.linkedin.com/feed/update/urn:li:share:7487527567630086144)
#### ASPEN
Mapping and statistical pipeline for sensitive detection of allele-specific expression and allelic variance in single-cell RNA-seq.
- Paper: [https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1013837](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1013837)
- Code: [https://github.com/ewonglab/ASPEN](https://github.com/ewonglab/ASPEN)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7424126045278273536](https://www.linkedin.com/feed/update/urn:li:share:7424126045278273536)

#### DAESC
Differential Allelic Expression Analysis using Single-Cell data
- Paper: [https://www.nature.com/articles/s41467-023-42016-9](https://www.nature.com/articles/s41467-023-42016-9)
- Code: [https://github.com/gqi/DAESC](https://github.com/gqi/DAESC)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7176566086765535232/](https://www.linkedin.com/feed/update/urn:li:share:7176566086765535232/)

### Perturbation Modeling & Virtual Cells

#### Cell2Sentence (C2S-Scale)
Cell2Sentence (C2S) framework represents scRNA-seq profiles as textual “cell sentences,” to train Large Language Models (LLMs) on a corpus comprising over one billion tokens of transcriptomic data, biological text, and metadata. Scaling the model to 27 billion parameters yields consistent improvements in predictive and generative capabilities and supports advanced downstream tasks that require synthesis of information across multi-cellular contexts. The C2S-Scale models were developed in collaboration with Google Research and Google DeepMind.
- Paper: [https://www.biorxiv.org/content/10.1101/2023.09.11.557287v4](https://www.biorxiv.org/content/10.1101/2023.09.11.557287v4)
- Paper: [https://www.biorxiv.org/content/10.1101/2025.04.14.648850v4](https://www.biorxiv.org/content/10.1101/2025.04.14.648850v4)
- Code: [https://github.com/rahuldhodapkar/cell2sentence](https://github.com/rahuldhodapkar/cell2sentence)
- Code: [https://github.com/vandijklab/cell2sentence](https://github.com/vandijklab/cell2sentence)
- Website: [https://www.vandijklab.org/c2s-scale](https://www.vandijklab.org/c2s-scale)
- LinkedIn posts:
  - [https://www.linkedin.com/feed/update/urn:li:share:7189231282097119232/](https://www.linkedin.com/feed/update/urn:li:share:7189231282097119232/)
  - [https://www.linkedin.com/feed/update/urn:li:share:7395039389648822272](https://www.linkedin.com/feed/update/urn:li:share:7395039389648822272)

#### CellFlow
Generative framework that predicts perturbed single-cell phenotypes using flow matching and optimal transport.
- Code: [https://github.com/theislab/CellFlow](https://github.com/theislab/CellFlow)
- Paper: [https://doi.org/10.1101/2025.04.11.648220](https://doi.org/10.1101/2025.04.11.648220)
- Website: [https://cellflow.readthedocs.io/en/latest/](https://cellflow.readthedocs.io/en/latest/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7433171902514233344](https://www.linkedin.com/feed/update/urn:li:ugcPost:7433171902514233344)

#### Cellograph
Semi-supervised framework that uses graph neural networks to quantify the effects of perturbations at single-cell granularity. Cellograph not only measures how prototypical cells are of each condition but also learns a latent space that is amenable to interpretable data visualization and clustering. The learned gene weight matrix from training reveals pertinent genes driving the differences between conditions. 
- Paper: [https://link.springer.com/article/10.1186/s12859-024-05641-9](https://link.springer.com/article/10.1186/s12859-024-05641-9)
- Code: [https://github.com/jashahir/cellograph](https://github.com/jashahir/cellograph)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7168951908731199488/](https://www.linkedin.com/feed/update/urn:li:share:7168951908731199488/)

#### CellOT
Method predicting single-cell perturbation responses from non-time-resolved data by learning optimal-transport maps between control and perturbed cell states using input convex neural networks.
- Paper: [https://www.nature.com/articles/s41592-023-01969-x](https://www.nature.com/articles/s41592-023-01969-x)
- Code: [https://www.research-collection.ethz.ch/entities/researchdata/a52a4e61-d00c-425c-83d5-655abcd8df49](https://www.research-collection.ethz.ch/entities/researchdata/a52a4e61-d00c-425c-83d5-655abcd8df49)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7164997102127759360/](https://www.linkedin.com/feed/update/urn:li:share:7164997102127759360/)

#### CONCERT
Niche-aware generative model that predicts perturbation-induced gene expression responses in spatial transcriptomics.
- Code: [https://github.com/mims-harvard/CONCERT](https://github.com/mims-harvard/CONCERT)
- Paper: [https://doi.org/10.1101/2025.11.08.686890](https://doi.org/10.1101/2025.11.08.686890)
- LinkedIn posts:
  - [https://www.linkedin.com/feed/update/urn:li:share:7411692887697932288](https://www.linkedin.com/feed/update/urn:li:share:7411692887697932288)
  - [https://www.linkedin.com/feed/update/urn:li:ugcPost:7521229898368208896](https://www.linkedin.com/feed/update/urn:li:ugcPost:7521229898368208896)

#### Continual Learning (CL) & Relative Representations (RR) Mapping
Expand single-cell atlases and link observational atlases to perturbational datasets using robust case–control integration without catastrophic forgetting
- Paper: [https://www.biorxiv.org/content/10.64898/2026.03.03.708171v3](https://www.biorxiv.org/content/10.64898/2026.03.03.708171v3)
- Code: [https://github.com/theislab/comparative_atlas](https://github.com/theislab/comparative_atlas)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7455260196605607936](https://www.linkedin.com/feed/update/urn:li:ugcPost:7455260196605607936)

#### CycleVI
CycleVI is a VAE-based deep generative model that disentangles cell cycle-driven transcriptional variation from other signals in scRNA-seq data.
- Paper: [https://academic.oup.com/bioinformatics/article/42/6/btag372/8714055](https://academic.oup.com/bioinformatics/article/42/6/btag372/8714055)
- Code: [https://www.github.com/jeuken/CycleVI](https://www.github.com/jeuken/CycleVI)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7496554551966359552](https://www.linkedin.com/feed/update/urn:li:share:7496554551966359552)

#### DEPICT
Transformer-based framework that predicts condition-matched, drug-induced transcriptional responses from baseline expression, drug features, and exposure settings.
- Code: [https://github.com/lazypuff/DEPICT](https://github.com/lazypuff/DEPICT)
- Paper: [https://doi.org/10.64898/2026.03.27.714886](https://doi.org/10.64898/2026.03.27.714886)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7450186770144595968](https://www.linkedin.com/feed/update/urn:li:share:7450186770144595968)

#### DynaVelo
DynaVelo uses a generative neural ODE to model joint RNA expression and TF-motif accessibility dynamics in single-cell multiome data, infer regulatory trajectories, and simulate perturbation responses.
- Paper: [https://doi.org/10.1038/s41587-026-03348-1](https://doi.org/10.1038/s41587-026-03348-1)
- Code: [https://github.com/karbalayghareh/DynaVelo](https://github.com/karbalayghareh/DynaVelo)
- Website: [https://doi.org/10.6084/m9.figshare.29169602](https://doi.org/10.6084/m9.figshare.29169602)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7522747635749978112](https://www.linkedin.com/feed/update/urn:li:share:7522747635749978112)

#### MitoPerturb-Seq
Single-cell platform combining pooled CRISPR screening with multiome profiling to measure nuclear transcription, chromatin accessibility, gRNAs, mtDNA sequence, copy number and heteroplasmy.
- Code: [https://github.com/JvdAlab/mitoPerturb-Seq](https://github.com/JvdAlab/mitoPerturb-Seq)
- Paper: [https://doi.org/10.1038/s41594-026-01779-7](https://doi.org/10.1038/s41594-026-01779-7)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7452723483534426112](https://www.linkedin.com/feed/update/urn:li:share:7452723483534426112)

#### OCOO-T
OCOO-T is a minimalist flow-matching Transformer that directly predicts continuous transcriptional perturbation responses.
- Paper: [https://doi.org/10.64898/2026.06.08.731000](https://doi.org/10.64898/2026.06.08.731000)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7490774205374955520](https://www.linkedin.com/feed/update/urn:li:share:7490774205374955520)

#### OmniCell
OmniCell is a tissue-contextual transcriptomic foundation model.
- Paper: [https://www.biorxiv.org/content/10.64898/2025.12.29.696804v3](https://www.biorxiv.org/content/10.64898/2025.12.29.696804v3)
- Code: [https://github.com/BGIResearch/omnicell](https://github.com/BGIResearch/omnicell)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7496212187472924672](https://www.linkedin.com/feed/update/urn:li:share:7496212187472924672)

#### PACMON
Bayesian pathway-guided multi-omics integration method to infer interpretable associations between perturbations and pathways.
- Code: [https://github.com/mlo-lab/pacmon](https://github.com/mlo-lab/pacmon)
- Paper: [https://doi.org/10.64898/2026.03.20.713295](https://doi.org/10.64898/2026.03.20.713295)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7454550268592951296](https://www.linkedin.com/feed/update/urn:li:share:7454550268592951296)

#### pertTF
Transformer-based, context-aware model for predicting single-cell perturbation effects.
- Code: [https://github.com/davidliwei/pertTF](https://github.com/davidliwei/pertTF)
- Paper: [https://doi.org/10.64898/2026.03.12.711379](https://doi.org/10.64898/2026.03.12.711379)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7454889006078808064](https://www.linkedin.com/feed/update/urn:li:share:7454889006078808064)

#### PerturbGen
Generative encoder-decoder transformer foundation model pre-trained on ~107 million single-cell transcriptomes to predict how genetic perturbations reshape cellular trajectories across experimentally observed stages.
- Code: [https://github.com/Lotfollahi-lab/Perturbgen/](https://github.com/Lotfollahi-lab/Perturbgen/)
- Code: [https://github.com/Lotfollahi-lab/Perturbgen-reproducibility](https://github.com/Lotfollahi-lab/Perturbgen-reproducibility)
- Paper: [https://doi.org/10.64898/2026.03.04.709254](https://doi.org/10.64898/2026.03.04.709254)
- Website: [https://cellatlas.io/perturbgen](https://cellatlas.io/perturbgen)
- LinkedIn posts:
  - [https://www.linkedin.com/feed/update/urn:li:share:7447293957312655360](https://www.linkedin.com/feed/update/urn:li:share:7447293957312655360)
  - [https://www.linkedin.com/feed/update/urn:li:share:7493675442013507584](https://www.linkedin.com/feed/update/urn:li:share:7493675442013507584)

#### Prophet
Transformer-based model for predicting cellular phenotypes from perturbations.
- Code: [https://github.com/theislab/prophet](https://github.com/theislab/prophet)
- Paper: [https://doi.org/10.1101/2024.08.12.607533](https://doi.org/10.1101/2024.08.12.607533)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7396905179046019072](https://www.linkedin.com/feed/update/urn:li:share:7396905179046019072)

#### RNA fingerprinting
Two-stage statistical framework learns denoised perturbation-specific transcriptional fingerprints and maps single-cell or grouped queries with Bayesian credible sets and Bayes factors.
- Paper: [https://www.cell.com/cell/abstract/S0092-8674(26)01119-0](https://www.cell.com/cell/abstract/S0092-8674(26)01119-0)
- Code: [https://www.github.com/satijalab/rna-fingerprinting](https://www.github.com/satijalab/rna-fingerprinting)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7520858696743235584](https://www.linkedin.com/feed/update/urn:li:share:7520858696743235584)

#### scGeneScope
Treatment-matched multimodal dataset pairing single-cell RNA sequencing with Cell Painting microscopy images for modeling cellular responses to chemical interventions.
- Code: [https://github.com/altoslabs/scGeneScope](https://github.com/altoslabs/scGeneScope)
- Website: [https://huggingface.co/datasets/altoslabs/scGeneScope](https://huggingface.co/datasets/altoslabs/scGeneScope)
- Website: [https://huggingface.co/datasets/altoslabs/scGeneScope](https://huggingface.co/datasets/altoslabs/scGeneScope)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7409156211394297856](https://www.linkedin.com/feed/update/urn:li:share:7409156211394297856)

#### sci-Plex-GxE
Combined single-cell genetic and chemical screening platform (sci-Plex-Gene-by-Environment) probing thousands of gene-by-drug combinations across over a million single-cell transcriptomes.
- Paper: [https://www.cell.com/cell-genomics/fulltext/S2666-979X(23)00339-7](https://www.cell.com/cell-genomics/fulltext/S2666-979X(23)00339-7)
- Code: [https://github.com/cole-trapnell-lab/sci-Plex-GxE](https://github.com/cole-trapnell-lab/sci-Plex-GxE)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7162472963902980098/](https://www.linkedin.com/feed/update/urn:li:share:7162472963902980098/)

#### scPert
Multi-modal LLM/knowledge-graph fusion Transformer predicting single-cell transcriptomic responses to genetic perturbations
- Paper: [https://www.biorxiv.org/content/10.64898/2026.04.24.720560v1](https://www.biorxiv.org/content/10.64898/2026.04.24.720560v1)
- Code: [https://github.com/AI4VirtualCell/scPert](https://github.com/AI4VirtualCell/scPert)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7462160418459942912/?skipRedirect=true](https://www.linkedin.com/feed/update/urn:li:share:7462160418459942912/?skipRedirect=true)

#### scPerturb
Database harmonizing 44 single-cell perturbation-response datasets (transcriptomics, proteomics, epigenomics) with a novel E-statistics/E-distance approach for quantifying perturbation effects.
- Paper: [https://www.nature.com/articles/s41592-023-02144-y](https://www.nature.com/articles/s41592-023-02144-y)
- Code: [https://github.com/sanderlab/scPerturb](https://github.com/sanderlab/scPerturb)
- Website: [https://projects.sanderlab.org/scperturb/](https://projects.sanderlab.org/scperturb/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7161365251462975492/](https://www.linkedin.com/feed/update/urn:li:share:7161365251462975492/)

#### SHERLOCK
Structured variational autoencoder that models single-cell perturbations as sparse latent interventions for causal and counterfactual response prediction.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.09.25.754573v1](https://www.biorxiv.org/content/10.64898/2026.09.25.754573v1)
- Code: [https://github.com/azizilab/SHERLOCK](https://github.com/azizilab/SHERLOCK)
- Code: [https://github.com/azizilab/SHERLOCK_Reproducibility](https://github.com/azizilab/SHERLOCK_Reproducibility)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7532083669134409729](https://www.linkedin.com/feed/update/urn:li:ugcPost:7532083669134409729)

#### Squidiff
Diffusion-based framework for modeling how cells develop and respond to perturbations across diverse biological contexts.
- Code: [https://github.com/siyuh/Squidiff](https://github.com/siyuh/Squidiff)
- Paper: [https://www.nature.com/articles/s41592-025-02877-y](https://www.nature.com/articles/s41592-025-02877-y)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7397575349422919680](https://www.linkedin.com/feed/update/urn:li:share:7397575349422919680)

#### Stack
Large-scale single-cell foundation model leveraging cellular context and in-context learning to generate cell embeddings and predict perturbations.
- Code: [https://github.com/ArcInstitute/stack](https://github.com/ArcInstitute/stack)
- Paper: [https://doi.org/10.64898/2026.01.09.698608](https://doi.org/10.64898/2026.01.09.698608)
- LinkedIn posts:
  - [https://www.linkedin.com/feed/update/urn:li:share:7421947190950055936](https://www.linkedin.com/feed/update/urn:li:share:7421947190950055936)
  - [https://www.linkedin.com/feed/update/urn:li:share:7491755419426619392](https://www.linkedin.com/feed/update/urn:li:share:7491755419426619392)

#### Tahoe-100M
A single-cell drug-perturbation atlas profiling approximately 100 million transcriptomes to map drug-induced phenotypes across cancer cell lines.
- Paper: [https://doi.org/10.1016/j.cell.2026.08.035](https://doi.org/10.1016/j.cell.2026.08.035)
- Code: [https://github.com/ArcInstitute/arc-virtual-cell-atlas](https://github.com/ArcInstitute/arc-virtual-cell-atlas)
- Website: [https://doi.org/10.5281/zenodo.21864540](https://doi.org/10.5281/zenodo.21864540)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7517968152580767745](https://www.linkedin.com/feed/update/urn:li:ugcPost:7517968152580767745)

#### TAP-seq
Targeted Perturb-seq method that amplifies predefined genes and gRNAs from single-cell cDNA via multiplex semi-nested PCR, concentrating sequencing on selected targets to cut cost and improve detection of weak regulatory effects (e.g., enhancer screens).
- Code: [https://github.com/argschwind/TAPseq](https://github.com/argschwind/TAPseq)
- Paper: [https://www.nature.com/articles/s41592-020-0837-5](https://www.nature.com/articles/s41592-020-0837-5)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7472307276905693184](https://www.linkedin.com/feed/update/urn:li:share:7472307276905693184)

#### TMEformer
Tumor-microenvironment-aware spatial transformer for in silico perturbation of tumor ecosystems, using a TME Context Encoding Module to build attention-derived context tokens from spatial neighbors and predict NEPC/CRPC transitions and TF drivers.
- Code: [https://github.com/lishensuo/tmeformer](https://github.com/lishensuo/tmeformer)
- Paper: [https://www.biorxiv.org/content/10.64898/2026.05.17.725770v1](https://www.biorxiv.org/content/10.64898/2026.05.17.725770v1)
- Website: [https://osf.io/p3qgu/overview?view_only=093ce25176974361a233252d89896ebe](https://osf.io/p3qgu/overview?view_only=093ce25176974361a233252d89896ebe)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7470109289643257858](https://www.linkedin.com/feed/update/urn:li:share:7470109289643257858)

### Single-cell Proteomics

#### DGAT
Dual-graph attention model that infers spatial protein expression from transcriptomics.
- Code: [https://github.com/osmanbeyoglulab/DGAT/](https://github.com/osmanbeyoglulab/DGAT/)
- Paper: [https://doi.org/10.1101/2025.07.05.662121](https://doi.org/10.1101/2025.07.05.662121)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7433557046051897344](https://www.linkedin.com/feed/update/urn:li:share:7433557046051897344)

#### dsb (denoised and scaled by background) method
Normalizing and denoising protein expression data from droplet-based single cell profiling.
- Paper: [https://www.nature.com/articles/s41467-022-29356-8](https://www.nature.com/articles/s41467-022-29356-8)
- Code: [https://github.com/niaid/dsb](https://github.com/niaid/dsb)
- R package: [https://cran.r-project.org/web/packages/dsb/index.html](https://cran.r-project.org/web/packages/dsb/index.html)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7135160509565157376/](https://www.linkedin.com/feed/update/urn:li:share:7135160509565157376/)

#### scLinear
A linear regression-based approach that predicts single-cell protein abundance based on RNA expression in unseen single-cell and spatial transcriptomics data.
- Paper: [https://www.nature.com/articles/s42003-024-05958-4](https://www.nature.com/articles/s42003-024-05958-4)
- Code: [https://github.com/DanHanh/scLinear](https://github.com/DanHanh/scLinear)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7177682937474138112/](https://www.linkedin.com/feed/update/urn:li:share:7177682937474138112/)

#### scplainer
Tool for the analysis of mass spectrometry-based single-cell proteomics (SCP) data.
- Paper: [https://link.springer.com/article/10.1186/s13059-025-03713-4](https://link.springer.com/article/10.1186/s13059-025-03713-4)
- R package: [https://bioconductor.org/packages/release/bioc/html/scp.html](https://bioconductor.org/packages/release/bioc/html/scp.html)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7170357577850077185/](https://www.linkedin.com/feed/update/urn:li:share:7170357577850077185/)

#### scPROTEIN
Framework for single-cell proteomics using multi-task heteroscedastic regression to estimate peptide uncertainty and graph contrastive learning to enhance cell embeddings, addressing missingness and batch effects.
- Paper: [https://www.nature.com/articles/s41592-024-02214-9](https://www.nature.com/articles/s41592-024-02214-9)
- Code: [https://github.com/TencentAILabHealthcare/scPROTEIN](https://github.com/TencentAILabHealthcare/scPROTEIN)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7198561767256428544/](https://www.linkedin.com/feed/update/urn:li:share:7198561767256428544/)

#### SEC-seq
Secretion-Encoded single-cell Sequencing: captures individual cells together with their secretions, enabling simultaneous analysis of protein secretion and transcriptome.
- Website: [https://www.partillion.com/secseq](https://www.partillion.com/secseq)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7158413844564844545/](https://www.linkedin.com/feed/update/urn:li:share:7158413844564844545/)

#### Soma-seq
Soma-seq is a method for simultaneous profiling of intracellular proteins and RNA in single somas from frozen human brain tissue.
- Paper: [https://doi.org/10.64898/2026.05.28.728561](https://doi.org/10.64898/2026.05.28.728561)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7484681812603183105](https://www.linkedin.com/feed/update/urn:li:ugcPost:7484681812603183105)

#### Vivo-seq
Droplet-based single-cell platform that integrates scRNA-seq with intracellular phospho-signaling via DES fixation.
- Paper: [https://doi.org/10.1016/j.celrep.2025.116006](https://doi.org/10.1016/j.celrep.2025.116006)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7404829727112396802](https://www.linkedin.com/feed/update/urn:li:share:7404829727112396802)

### Single-cell Hi-C

#### Hi-Cformer
Transformer-based, multi-scale model for single-cell Hi-C embedding, imputation, and annotation.
- Paper: [https://www.biorxiv.org/content/10.1101/2025.08.04.668453v2](https://www.biorxiv.org/content/10.1101/2025.08.04.668453v2)
- Code: [https://github.com/Xiaoqing-Wu02/Hi-Cformer](https://github.com/Xiaoqing-Wu02/Hi-Cformer)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7446661289487151104](https://www.linkedin.com/feed/update/urn:li:share:7446661289487151104)

### Long-read & Isoform-resolved Analysis

#### Amaranth
Amaranth is a reference-based single-cell RNA-seq transcript assembler that models and integrates UMI-linked and internal Smart-seq3 reads for accurate, cell-specific transcript reconstruction.
- Paper: [https://academic.oup.com/bioinformatics/article/42/Supplement_1/btag292/8726313](https://academic.oup.com/bioinformatics/article/42/Supplement_1/btag292/8726313)
- Code: [https://github.com/Shao-Group/amaranth](https://github.com/Shao-Group/amaranth)
- Code: [https://github.com/Shao-Group/amaranth-test](https://github.com/Shao-Group/amaranth-test)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7498013156217184256](https://www.linkedin.com/feed/update/urn:li:ugcPost:7498013156217184256)

#### ANCHOR
ANCHOR is a haplotype-aware framework for de novo RNA-only variant calling and isoform-resolved allelic quantification from single-cell long-read RNA-seq without requiring a phased genotype.
- Paper: [https://doi.org/10.64898/2026.06.08.730656](https://doi.org/10.64898/2026.06.08.730656)
- Code: [https://github.com/fzc1997/ANCHOR](https://github.com/fzc1997/ANCHOR)
- Code: [https://github.com/fzc1997/ANCHOR-paper](https://github.com/fzc1997/ANCHOR-paper)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7487527567630086144](https://www.linkedin.com/feed/update/urn:li:share:7487527567630086144)
#### IsoDiffR
R package to identify cell-type-specific differentially expressed RNA isoforms from long-read single-cell RNA sequencing data.
- Code: [https://github.com/Eveqian98/IsoDiffR](https://github.com/Eveqian98/IsoDiffR)
- Paper: [https://doi.org/10.1093/bioinformatics/btaf664](https://doi.org/10.1093/bioinformatics/btaf664)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7423025046069096449](https://www.linkedin.com/feed/update/urn:li:ugcPost:7423025046069096449)

#### Longcell
Analyze Nanopore long read sequencing dataset based on 10X single cell sequencing to get isoform quantification and differential alternative splicing analysis.
- Paper: [https://www.nature.com/articles/s41467-025-60902-2](https://www.nature.com/articles/s41467-025-60902-2)
- Code: [https://github.com/yuntianf/LongcellPre](https://github.com/yuntianf/LongcellPre)
- Code: [https://github.com/yuntianf/Longcell](https://github.com/yuntianf/Longcell)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7364711343314161665](https://www.linkedin.com/feed/update/urn:li:share:7364711343314161665)

#### ScISOr-ATAC
ScISOr-ATAC combines isoform-resolved RNA-seq and ATAC-seq to measure splicing and chromatin accessibility simultaneously.
- Paper: [https://www.nature.com/articles/s41592-025-02847-4](https://www.nature.com/articles/s41592-025-02847-4)
- Code: [https://github.com/BuysDB/SingleCellMultiOmics](https://github.com/BuysDB/SingleCellMultiOmics)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7364707784442937344](https://www.linkedin.com/feed/update/urn:li:share:7364707784442937344)

#### scKenver
scKenver is a containerized Nextflow benchmarking workflow for long-read single-cell and spatial RNA-seq tools.
- Paper: [https://doi.org/10.1093/nargab/lqag070](https://doi.org/10.1093/nargab/lqag070)
- Code: [https://github.com/alihamraoui/scKenver](https://github.com/alihamraoui/scKenver)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7503822386312601601](https://www.linkedin.com/feed/update/urn:li:share:7503822386312601601)

#### SCLR-seq review
This review explores the growing utility of SCLR-seq, highlighting recent developments in bioinformatics tools and pipelines designed for SCLR-seq data analysis.
- Paper: [https://doi.org/10.1093/bib/bbaf655](https://doi.org/10.1093/bib/bbaf655)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7429199474922696704](https://www.linkedin.com/feed/update/urn:li:ugcPost:7429199474922696704)

#### SCOTCH
Isoform-level characterization of gene expression through long-read single-cell RNA sequencing.
- Paper: [https://www.linkedin.com/posts/alfonso-saera-vila_isoform-analytics-scotch-the-study-share-7480627346455207936-gD5M](https://www.linkedin.com/posts/alfonso-saera-vila_isoform-analytics-scotch-the-study-share-7480627346455207936-gD5M)
- Code: [https://github.com/WGLab/SCOTCH](https://github.com/WGLab/SCOTCH)
- LinkedIn posts:
  - [https://www.linkedin.com/feed/update/urn:li:share:7198988321941815296/](https://www.linkedin.com/feed/update/urn:li:share:7198988321941815296/)
  - [https://www.linkedin.com/feed/update/urn:li:share:7480627346455207936](https://www.linkedin.com/feed/update/urn:li:share:7480627346455207936)

#### VDJcraft
Pipeline for comprehensive characterization of V(D)J recombination from long-read transcriptomic sequencing data.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.04.01.715879v1](https://www.biorxiv.org/content/10.64898/2026.04.01.715879v1)
- Code: [https://github.com/kailihu-uab/VDJcraft](https://github.com/kailihu-uab/VDJcraft)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7449815567781363714](https://www.linkedin.com/feed/update/urn:li:share:7449815567781363714)

### Epigenomics & Chromatin Accessibility

#### AMP-AD multi-ethnic snRNA/snATAC atlas
AMP-AD multi-ethnic snRNA/snATAC atlas is a multi-region single-nucleus multi-omics resource linking cell-type programs to Alzheimer’s pathology.
- Paper: [https://doi.org/10.1038/s41586-026-10793-0](https://doi.org/10.1038/s41586-026-10793-0)
- Website: [https://vmenon.shinyapps.io/ampad2_snrnaseq](https://vmenon.shinyapps.io/ampad2_snrnaseq)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7504975533542383618](https://www.linkedin.com/feed/update/urn:li:ugcPost:7504975533542383618)

#### ConvNet-VAEs
Framework for analyzing single-cell epigenomic data using 1D-convolutional neural networks.
- Paper: [https://academic.oup.com/bioinformatics/article/41/1/btae705/7958576](https://academic.oup.com/bioinformatics/article/41/1/btae705/7958576)
- Code: [https://github.com/welch-lab/ConvNetVAE](https://github.com/welch-lab/ConvNetVAE)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7181230308900401153/](https://www.linkedin.com/feed/update/urn:li:share:7181230308900401153/)

#### CREsted
Python package for end-to-end modeling, interpretation and design of cell-type-specific enhancers from scATAC-seq across tissues and species.
- Code: [https://github.com/aertslab/CREsted](https://github.com/aertslab/CREsted)
- Code: [https://github.com/aertslab/CREsted-paper](https://github.com/aertslab/CREsted-paper)
- Code: [https://zenodo.org/records/15045960](https://zenodo.org/records/15045960)
- Code: [https://zenodo.org/records/17791384](https://zenodo.org/records/17791384)
- Paper: [https://doi.org/10.1038/s41592-026-03057-2](https://doi.org/10.1038/s41592-026-03057-2)
- Website: [https://crested.readthedocs.io/](https://crested.readthedocs.io/)
- Website: [https://resources.aertslab.org/CREsted](https://resources.aertslab.org/CREsted)
- Website: [https://resources.aertslab.org/CREsted/manuscript_data](https://resources.aertslab.org/CREsted/manuscript_data)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7450893676702126080](https://www.linkedin.com/feed/update/urn:li:ugcPost:7450893676702126080)

#### DeepDETAILS
DeepDETAILS is a quasi-supervised deep learning framework that reconstructs cell-type-specific regulatory signals at base-pair resolution from bulk sequencing using sc/snATAC-seq reference libraries.
- Paper: [https://doi.org/10.1101/2025.04.02.646189](https://doi.org/10.1101/2025.04.02.646189)
- Code: [https://github.com/haiyuan-yu-lab/DeepDETAILS](https://github.com/haiyuan-yu-lab/DeepDETAILS)
- Code: [https://github.com/haiyuan-yu-lab/DeepDETAILS-analysis](https://github.com/haiyuan-yu-lab/DeepDETAILS-analysis)
- Website: [https://details.yulab.org](https://details.yulab.org)
- LinkedIn posts:
  - [https://www.linkedin.com/feed/update/urn:li:share:7507851392582201344](https://www.linkedin.com/feed/update/urn:li:share:7507851392582201344)
  - [https://www.linkedin.com/feed/update/urn:li:share:7500921069436903424](https://www.linkedin.com/feed/update/urn:li:share:7500921069436903424)
  - [https://www.linkedin.com/feed/update/urn:li:share:7498384351710085120](https://www.linkedin.com/feed/update/urn:li:share:7498384351710085120)

#### DeepSCENIC
Interpretable deep-learning framework that combines pretrained sequence-to-function models with single-cell multiome data to infer transcription-factor, regulatory-element and target-gene networks.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.09.18.752607v1.full](https://www.biorxiv.org/content/10.64898/2026.09.18.752607v1.full)
- Code: [https://github.com/aertslab/deepSCENIC](https://github.com/aertslab/deepSCENIC)
- Code: [https://github.com/aertslab/deepSCENIC_analyses](https://github.com/aertslab/deepSCENIC_analyses)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7515453701751435264](https://www.linkedin.com/feed/update/urn:li:ugcPost:7515453701751435264)

#### enCORE
Network-based framework reconstructing clustered open regulatory elements (COREs) from scATAC-seq by integrating co-accessibility, TF motif information, genomic distance, and enhancer network topology, more robust to sparsity than alternative annotations.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.03.17.712366v10](https://www.biorxiv.org/content/10.64898/2026.03.17.712366v10)
- Code: [https://github.com/R-Krait/enCORE](https://github.com/R-Krait/enCORE)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7468924985881968641](https://www.linkedin.com/feed/update/urn:li:ugcPost:7468924985881968641)

#### EpiAgent
Transformer based framework built specifically for scATAC seq.
- Code: [https://github.com/xy-chen16/EpiAgent](https://github.com/xy-chen16/EpiAgent)
- Paper: [https://www.nature.com/articles/s41592-025-02822-z](https://www.nature.com/articles/s41592-025-02822-z)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7406619508041285633](https://www.linkedin.com/feed/update/urn:li:share:7406619508041285633)

#### Epiregulon
Construct gene regulatory networks and infer transcription factor (TF) activity in single cells by integration of scATAC-seq and scRNA-seq data and incorporation of public bulk TF ChIP-seq data
- Paper: [https://www.nature.com/articles/s41467-025-62252-5](https://www.nature.com/articles/s41467-025-62252-5)
- Code: [https://github.com/xiaosaiyao/epiregulon](https://github.com/xiaosaiyao/epiregulon)
- LinkedIn post:
  - [https://www.linkedin.com/feed/update/urn:li:share:7144252151203102720/](https://www.linkedin.com/feed/update/urn:li:share:7144252151203102720/)
  - [https://www.linkedin.com/feed/update/urn:li:ugcPost:7451167980312489985](https://www.linkedin.com/feed/update/urn:li:ugcPost:7451167980312489985)

#### Pan-Cancer Epigenetic Atlas
Integrative multi-omic atlas across 11 cancer types characterizing chromatin decondensation dynamics and epigenetic regulation during cancer initiation, progression and metastasis.
- Paper: [https://www.nature.com/articles/s41586-023-06682-5#CancerResearch](https://www.nature.com/articles/s41586-023-06682-5#CancerResearch)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7131566567338745857/](https://www.linkedin.com/feed/update/urn:li:share:7131566567338745857/)

#### scATAcat
Cell-type annotation tool for scATAC-seq that co-embeds characterized bulk-ATAC prototype accessibility profiles with pseudobulk single-cell clusters in PCA space to assign labels by spatial distance.
- Paper: [https://academic.oup.com/nargab/article/6/4/lqae135/7815643](https://academic.oup.com/nargab/article/6/4/lqae135/7815643)
- Code: [https://github.com/aybugealtay/scATAcat](https://github.com/aybugealtay/scATAcat)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7164159071283994625/](https://www.linkedin.com/feed/update/urn:li:share:7164159071283994625/)

#### scEpi2-seq
Single-cell multi-omic detection of DNA methylation and histone modifications.
- Paper: [https://www.nature.com/articles/s41592-025-02847-4](https://www.nature.com/articles/s41592-025-02847-4)
- Code: [https://github.com/BuysDB/SingleCellMultiOmics](https://github.com/BuysDB/SingleCellMultiOmics)
- Code: [https://github.com/cgeisenberger/taps-manuscript](https://github.com/cgeisenberger/taps-manuscript)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7378833536415514625](https://www.linkedin.com/feed/update/urn:li:share:7378833536415514625)

#### ScISOr-ATAC
ScISOr-ATAC combines isoform-resolved RNA-seq and ATAC-seq to measure splicing and chromatin accessibility simultaneously.
- Paper: [https://www.nature.com/articles/s41592-025-02847-4](https://www.nature.com/articles/s41592-025-02847-4)
- Code: [https://github.com/BuysDB/SingleCellMultiOmics](https://github.com/BuysDB/SingleCellMultiOmics)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7364707784442937344](https://www.linkedin.com/feed/update/urn:li:share:7364707784442937344)

#### scooby
sequence-to-function model predicting multimodal single-cell RNA+ATAC profiles from DNA sequence windows
- Paper: [https://www.nature.com/articles/s41592-025-02854-5](https://www.nature.com/articles/s41592-025-02854-5)
- Code: [https://github.com/gagneurlab/scooby/](https://github.com/gagneurlab/scooby/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7468650685358698496](https://www.linkedin.com/feed/update/urn:li:share:7468650685358698496)

#### scTAM-seq
scTAM-seq addresses the critical challenges of noise and low throughput in single-cell DNA methylation analysis.
- Paper: [https://link.springer.com/article/10.1186/s13059-022-02796-7](https://link.springer.com/article/10.1186/s13059-022-02796-7)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7193914888161837058/](https://www.linkedin.com/feed/update/urn:li:share:7193914888161837058/)

#### SHARE-Topic
SHARE-Topic is a Bayesian Hierarchical model and used to infer gene-region interactions from single-cell multi-omics data. SHARE-Topic provides latent representations for cells, genes, and accessible chromatin regions.
- Paper: [https://link.springer.com/article/10.1186/s13059-024-03180-3](https://link.springer.com/article/10.1186/s13059-024-03180-3)
- Code: [https://github.com/Nour899/SHARE-Topic](https://github.com/Nour899/SHARE-Topic)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7172903947362254848/](https://www.linkedin.com/feed/update/urn:li:share:7172903947362254848/)

#### SnapATAC2
Python tool for single-cell epigenomics analysis.
- Paper: [https://www.nature.com/articles/s41592-023-02139-9](https://www.nature.com/articles/s41592-023-02139-9)
- Code: [https://github.com/scverse/SnapATAC2](https://github.com/scverse/SnapATAC2)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7160527773864755202/](https://www.linkedin.com/feed/update/urn:li:share:7160527773864755202/)

### Phenotype & Clinical Outcome Association

#### PENCIL
Supervised learning framework to identify high-confidence phenotype-associated subpopulations from single-cell data.
- Paper: [https://www.nature.com/articles/s42256-023-00656-y](https://www.nature.com/articles/s42256-023-00656-y)
- Code: [https://github.com/cliffren/PENCIL](https://github.com/cliffren/PENCIL)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7180493095107522560/](https://www.linkedin.com/feed/update/urn:li:share:7180493095107522560/)

#### PhytoCell
PhytoCell is an ensemble learning framework to identify biomarker genes and classify cell subpopulations in plant single-cell RNA-seq data.
- Paper: [https://www.sciencedirect.com/science/article/pii/S2214514126000760](https://www.sciencedirect.com/science/article/pii/S2214514126000760)
- Website: [https://cgris.net/phyto](https://cgris.net/phyto)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7486681988087672832](https://www.linkedin.com/feed/update/urn:li:share:7486681988087672832)

#### pyCellPhenoX
Explainable Machine Learning Method for Identifying Cell Phenotypes To Predict Clinical Outcomes from Single-Cell Multi-Omics
- Paper: [https://advanced.onlinelibrary.wiley.com/doi/10.1002/advs.202503289](https://advanced.onlinelibrary.wiley.com/doi/10.1002/advs.202503289)
- Code: [https://github.com/fanzhanglab/pyCellPhenoX](https://github.com/fanzhanglab/pyCellPhenoX)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7404521122479673344](https://www.linkedin.com/feed/update/urn:li:share:7404521122479673344)

#### RisQ
RisQ is a transformer-based multimodal framework that learns a unified representation of human health to predict disease risk.
- Paper: [https://www.medrxiv.org/content/10.64898/2026.07.07.26357373v1](https://www.medrxiv.org/content/10.64898/2026.07.07.26357373v1)
- Code: [https://github.com/RisQ-Lab/RisQ](https://github.com/RisQ-Lab/RisQ)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7496828849599598593](https://www.linkedin.com/feed/update/urn:li:ugcPost:7496828849599598593)

#### scCap
scCap is an annotation-free framework that predicts patient phenotypes from single-cell RNA sequencing data without using predefined cell-type annotations during training.
- Paper: [https://doi.org/10.1093/bib/bbag395](https://doi.org/10.1093/bib/bbag395)
- Code: [https://github.com/mjuailab/scCap](https://github.com/mjuailab/scCap)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7502438815010148352](https://www.linkedin.com/feed/update/urn:li:share:7502438815010148352)

#### scRNA-ML Biomarker Workflow
scRNA-ML Biomarker Workflow is an end-to-end machine-learning framework for discovering biomarkers from single-cell RNA-seq.
- Paper: [https://doi.org/10.3389/fbinf.2026.1767362](https://doi.org/10.3389/fbinf.2026.1767362)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7508190213668646913](https://www.linkedin.com/feed/update/urn:li:share:7508190213668646913)

#### scSurv
Method that links single-cell transcriptomes to patient survival by combining a Cox proportional hazards model with a conditional variational autoencoder for cell-level deconvolution.
- Paper: [https://doi.org/10.1093/bioinformatics/btaf671](https://doi.org/10.1093/bioinformatics/btaf671)
- Code: [https://github.com/3254c/scSurv](https://github.com/3254c/scSurv)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7455967109500612608](https://www.linkedin.com/feed/update/urn:li:ugcPost:7455967109500612608)

#### scSurvival
Attention-based multiple-instance Cox regression modeling tumor samples as cell ensembles to predict survival
- Paper: [https://aacrjournals.org/cancerdiscovery/article/16/5/931/784405/scSurvival-Single-Cell-Survival-Analysis-of](https://aacrjournals.org/cancerdiscovery/article/16/5/931/784405/scSurvival-Single-Cell-Survival-Analysis-of)
- Code: [https://github.com/cliffren/scSurvival ](https://github.com/cliffren/scSurvival )
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7466388268725456897/?skipRedirect=true](https://www.linkedin.com/feed/update/urn:li:share:7466388268725456897/?skipRedirect=true)


#### scTREND
Deep generative framework that integrates single-cell latent representations from a VAE with bulk-level cell-type proportions and hazard coefficients. Computates patient-level risk scores and identifies cell populations whose prognostic impact dynamically changes across time and clinical conditions
- Paper: [https://www.biorxiv.org/content/10.64898/2026.01.26.701686v1](https://www.biorxiv.org/content/10.64898/2026.01.26.701686v1)
- Code: [https://github.com/R301Carbine/scTREND](https://github.com/R301Carbine/scTREND)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7434630778753331200](https://www.linkedin.com/feed/update/urn:li:share:7434630778753331200)

#### SLIDE
Data-distribution-free approach to analyze high-dimensional multiomic datasets and uncover latent factors that drive the outcome of interest
- Paper: [https://www.nature.com/articles/s41592-024-02175-z](https://www.nature.com/articles/s41592-024-02175-z)
- Code: [https://github.com/jishnu-lab/SLIDE](https://github.com/jishnu-lab/SLIDE)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7176845297245896705/](https://www.linkedin.com/feed/update/urn:li:share:7176845297245896705/)

#### TissueFormer
Extending single-cell foundation models to predict population-level phenotypes
- Paper: [https://link.springer.com/article/10.1186/s12859-026-06490-4](https://link.springer.com/article/10.1186/s12859-026-06490-4)
- Code: [https://github.com/ZadorLaboratory/TissueFormer](https://github.com/ZadorLaboratory/TissueFormer)
- LinkedIn posts:
  - [https://www.linkedin.com/posts/alfonso-saera-vila_population-level-phenotype-prediction-activity-7467572582360252416-Bjlj](https://www.linkedin.com/posts/alfonso-saera-vila_population-level-phenotype-prediction-activity-7467572582360252416-Bjlj)
  - [https://www.linkedin.com/feed/update/urn:li:ugcPost:7506701406561824768](https://www.linkedin.com/feed/update/urn:li:ugcPost:7506701406561824768)

### Metagenomics

#### microcapsule-integrated smRandom-seq
microcapsule-integrated smRandom-seq uses semipermeable PEGDA-dextran microcapsules to retain released nucleic acids for fixation-free high-throughput single-microbe RNA sequencing.
- Paper: [https://doi.org/10.1002/advs.77013](https://doi.org/10.1002/advs.77013)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7513969228782223361](https://www.linkedin.com/feed/update/urn:li:share:7513969228782223361)

#### SMAGLinker
Integration of single-cell genomics with metagenomics to improve the quality and accuracy of metagenome-assembled genomes (MAGs) by using single-cell amplified genomes (SAGs) as binning guides.
- Paper: [https://link.springer.com/article/10.1186/s40168-021-01152-4](https://link.springer.com/article/10.1186/s40168-021-01152-4)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7188100582333706242/](https://www.linkedin.com/feed/update/urn:li:share:7188100582333706242/)

---

## Spatial Omics

### Experimental Technologies

#### Aggregate DVP
Spatial proteomics workflow that combines AI-guided imaging, laser microdissection, and mass spectrometry to profile morphologically defined protein aggregates and matched compartments.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.10.30.763157v2](https://www.biorxiv.org/content/10.64898/2026.10.30.763157v2)
- Code: [https://github.com/MannLabs/alphapepCools](https://github.com/MannLabs/alphapepCools)
- Code: [https://github.com/MarcMarc94/aggregateDVP_analysis](https://github.com/MarcMarc94/aggregateDVP_analysis)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7528468844479188993](https://www.linkedin.com/feed/update/urn:li:share:7528468844479188993)

#### DBiTplus
Method that integrates sequencing-based spatial transcriptomics with high-plex immunofluorescence imaging on the same tissue section.
- Code: [https://github.com/Janezjz/DBiT-plus/](https://github.com/Janezjz/DBiT-plus/)
- Paper: [https://doi.org/10.1038/s41592-025-02948-0](https://doi.org/10.1038/s41592-025-02948-0)
- Paper: [https://doi.org/10.5281/zenodo.16827046](https://doi.org/10.5281/zenodo.16827046)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7442240911381721088](https://www.linkedin.com/feed/update/urn:li:share:7442240911381721088)

#### Deep-STARmap & Deep-RIBOmap
3D spatial transcriptomics and translatomics in thick tissue blocks.
- Paper: [https://www.nature.com/articles/s41592-025-02867-0](https://www.nature.com/articles/s41592-025-02867-0)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7409594544503066625](https://www.linkedin.com/feed/update/urn:li:share:7409594544503066625)

#### Open-ST
Sequencing-based, open-source method for studying tissue molecular organization in 3D, designed to be user-friendly, high-resolution, cost-efficient and scalable.
- Paper: [https://doi.org/10.1016/j.cell.2024.05.055](https://doi.org/10.1016/j.cell.2024.05.055)
- Code: [https://rajewsky-lab.github.io/openst/latest/](https://rajewsky-lab.github.io/openst/latest/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7161795962493886465/](https://www.linkedin.com/feed/update/urn:li:share:7161795962493886465/)

#### Organelle Immuno-Capture Spatial Proteomics
High-resolution subcellular proteomic mapping method combining organelle immuno-capture with mass spectrometry, mapping over 7,600 proteins across membranous and membrane-less compartments.
- Paper: [https://www.cell.com/cell/fulltext/S0092-8674(24)01344-8](https://www.cell.com/cell/fulltext/S0092-8674(24)01344-8)
- Code: [https://github.com/czbiohub-sf/Organelle_IP_analyses_and_figures](https://github.com/czbiohub-sf/Organelle_IP_analyses_and_figures)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7160210595672145923/](https://www.linkedin.com/feed/update/urn:li:share:7160210595672145923/)

#### Perturb-DBiT
Perturb-DBiT is a sequencing-based spatial functional genomics platform that co-barcodes total RNA and CRISPR sgRNAs in intact tissue sections using PAC and DC chemistries.
- Paper: [https://doi.org/10.1038/s41587-026-03127-y](https://doi.org/10.1038/s41587-026-03127-y)
- Code: [https://github.com/abaysoy/Perturb_DBiT](https://github.com/abaysoy/Perturb_DBiT)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7495476447105503233](https://www.linkedin.com/feed/update/urn:li:share:7495476447105503233)

#### RAEFISH
Imaging-based, sequencing-free spatial transcriptomics assay that uses reversed padlock probes, rolling-circle amplification and barcoded readout to profile transcripts at single-molecule resolution.
- Paper: [https://doi.org/10.1016/j.cell.2025.09.006](https://doi.org/10.1016/j.cell.2025.09.006)
- Website: [https://campuspress.yale.edu/wanglab/RAEFISH/](https://campuspress.yale.edu/wanglab/RAEFISH/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7517122575232241666](https://www.linkedin.com/feed/update/urn:li:ugcPost:7517122575232241666)

#### REZCUE
Non-destructive antigen retrieval chemistry enables uniform 3D immunostaining of archived FFPE tissue while preserving nucleic acids and proteins for spatial multi-omic profiling.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.10.06.757132v1](https://www.biorxiv.org/content/10.64898/2026.10.06.757132v1)
- Code: [https://github.com/heiminglai/REZCUE](https://github.com/heiminglai/REZCUE)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7521594647840903168](https://www.linkedin.com/feed/update/urn:li:share:7521594647840903168)

#### Seq-Scope-X
Sequencing-based spatial omics platform that combines tissue expansion with submicrometer Seq-Scope for sub-diffraction transcriptome and high-plex proteome profiling.
- Paper: [https://doi.org/10.1038/s41467-026-69346-8](https://doi.org/10.1038/s41467-026-69346-8)
- Code: [https://github.com/seqscope/NovaScope](https://github.com/seqscope/NovaScope)
- Code: [https://github.com/seqscope/spatula](https://github.com/seqscope/spatula)
- Code: [https://github.com/seqscope/NovaScope-exemplary-downstream-analysis](https://github.com/seqscope/NovaScope-exemplary-downstream-analysis)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7510696732960149504](https://www.linkedin.com/feed/update/urn:li:ugcPost:7510696732960149504)

#### Slide-GoTags
Slide-GoTags is a targeted single-nucleus multimodal spatial transcriptomics workflow to map neoantigen-mutant tumor clones and their cognate T cells.
- Paper: [https://doi.org/10.1038/s41587-026-03194-1](https://doi.org/10.1038/s41587-026-03194-1)
- Code: [https://github.com/amitsud/Slide-GoTags](https://github.com/amitsud/Slide-GoTags)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7505284485710635008](https://www.linkedin.com/feed/update/urn:li:share:7505284485710635008)

#### Slide-tags
Single-nucleus barcoding technology for multimodal spatial genomics, tagging nuclei within intact tissue via DNA-barcoded bead oligonucleotides at <10 μm resolution.
- Paper: [https://www.nature.com/articles/s41586-023-06837-4](https://www.nature.com/articles/s41586-023-06837-4)
- Code: [https://github.com/broadchenf/Slide-tags](https://github.com/broadchenf/Slide-tags)
- LinkedIn posts:
  - [https://www.linkedin.com/feed/update/urn:li:share:7203325904637304832/](https://www.linkedin.com/feed/update/urn:li:share:7203325904637304832/)
  - [https://www.linkedin.com/feed/update/urn:li:share:7162081811680878593/](https://www.linkedin.com/feed/update/urn:li:share:7162081811680878593/)
  - [https://www.linkedin.com/feed/update/urn:li:share:7144990445809418241/](https://www.linkedin.com/feed/update/urn:li:share:7144990445809418241/)

#### Spl-ISO-Seq2
Stereo-seq-based spatial long-read transcriptomics protocol for near-single-cell-resolution isoform mapping in tissue.
- Paper: [https://doi.org/10.1038/s41592-026-03211-w](https://doi.org/10.1038/s41592-026-03211-w)
- Code: [https://github.com/algbio/spl-IsoQuant](https://github.com/algbio/spl-IsoQuant)
- Code: [https://github.com/tilgnerlab/Spl-IsoFind](https://github.com/tilgnerlab/Spl-IsoFind)
- Code: [https://github.com/tilgnerlab/Spl-IsoFind_reproducibility](https://github.com/tilgnerlab/Spl-IsoFind_reproducibility)
- Website: [https://spatialisoforms.weill.cornell.edu](https://spatialisoforms.weill.cornell.edu)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7538276969453387776](https://www.linkedin.com/feed/update/urn:li:share:7538276969453387776)

### Preprocessing & Quality Control

#### Malva
Malva is a platform for ultrafast, reference-free interrogation of raw RNA sequence space in single-cell and spatial transcriptomics.
- Paper: [https://doi.org/10.1038/s41586-026-10975-w](https://doi.org/10.1038/s41586-026-10975-w)
- Code: [https://github.com/malva-bio/malva](https://github.com/malva-bio/malva)
- Website: [https://malva.mdc-berlin.de](https://malva.mdc-berlin.de)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7508531212903153664](https://www.linkedin.com/feed/update/urn:li:share:7508531212903153664)

#### MisTIC
Probabilistic variational Bayesian model that corrects transcript misassignment in imaging-based spatial transcriptomics at the individual-transcript level.
- Code: [https://github.com/yunguan-wang/MisTIC-Wanglab](https://github.com/yunguan-wang/MisTIC-Wanglab)
- Paper: [https://doi.org/10.64898/2025.12.11.693759](https://doi.org/10.64898/2025.12.11.693759)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7428893459178041344](https://www.linkedin.com/feed/update/urn:li:share:7428893459178041344)

#### Off-target Probe Tracker (OPT)
Off-target Probe Tracker aligns Xenium probe target sequences to transcriptome annotations to predict off-target probe binding in spatial transcriptomics panels.
- Paper: [https://elifesciences.org/reviewed-preprints/107070](https://elifesciences.org/reviewed-preprints/107070)
- Code: [https://github.com/JEFworks-Lab/off-target-probe-tracker](https://github.com/JEFworks-Lab/off-target-probe-tracker)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7513233451278602240](https://www.linkedin.com/feed/update/urn:li:ugcPost:7513233451278602240)

#### ResolVI
Probabilistic model that separates true cell expression from diffusion and background noise in spatial transcriptomics count data.
- Paper: [https://doi.org/10.1038/s41592-026-03212-9](https://doi.org/10.1038/s41592-026-03212-9)
- Code: [https://github.com/scverse/scvi-tools](https://github.com/scverse/scvi-tools)
- Code: [https://github.com/YosefLab/resolvi-reproducibility](https://github.com/YosefLab/resolvi-reproducibility)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7516848265745760258](https://www.linkedin.com/feed/update/urn:li:share:7516848265745760258)

#### SCALPEL
Modular pipeline for processing large-scale spatial transcriptomics datasets.
- Code: [https://github.com/AllenInstitute/spots-in-space](https://github.com/AllenInstitute/spots-in-space)
- Paper: [https://doi.org/10.64898/2026.01.09.698732](https://doi.org/10.64898/2026.01.09.698732)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7429557340145737729](https://www.linkedin.com/feed/update/urn:li:ugcPost:7429557340145737729)

#### SegTraQ
SegTraQ quantifies segmentation and transcript-assignment quality in spatial transcriptomics using complementary metrics on SpatialData objects for method evaluation and quality control.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.12.08.772380v1](https://www.biorxiv.org/content/10.64898/2026.12.08.772380v1)
- Code: [https://github.com/LazDaria/SegTraQ](https://github.com/LazDaria/SegTraQ)
- Website: [https://lazdaria.github.io/SegTraQ](https://lazdaria.github.io/SegTraQ)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7541538764934864896](https://www.linkedin.com/feed/update/urn:li:share:7541538764934864896)

#### SEraster
Preprocessing framework for spatial omics, enhances the scalability and efficiency of analyzing large spatial omics datasets by employing a rasterization strategy that aggregates cellular data into spatial pixels.
- Paper: [https://academic.oup.com/bioinformatics/article/40/7/btae412/7696710](https://academic.oup.com/bioinformatics/article/40/7/btae412/7696710)
- Code: [https://github.com/JEFworks-Lab/SEraster](https://github.com/JEFworks-Lab/SEraster)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7196843688591814657/](https://www.linkedin.com/feed/update/urn:li:share:7196843688591814657/)

#### Smoother
Python/PyTorch toolkit for modeling spatial dependency and enforcing spatial coherence in spatial omics.
- Paper: [https://link.springer.com/article/10.1186/s13059-023-03138-x](https://link.springer.com/article/10.1186/s13059-023-03138-x)
- Code: [https://github.com/JiayuSuPKU/Smoother/](https://github.com/JiayuSuPKU/Smoother/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7148931352652931072/](https://www.linkedin.com/feed/update/urn:li:share:7148931352652931072/)

#### SpaceBlocks
Snakemake workflow that standardizes platform-specific spatial transcriptomics data in AnnData and coordinates expert-supervised QC, annotation, and cohort-level downstream analysis.
- Paper: [http://biorxiv.org/content/10.64898/2026.10.30.763100v1](http://biorxiv.org/content/10.64898/2026.10.30.763100v1)
- Code: [https://github.com/cbib/SpaceBlocks](https://github.com/cbib/SpaceBlocks)
- Website: [https://snakemake.github.io/snakemake-workflow-catalog/docs/workflows/cbib/SpaceBlocks.html](https://snakemake.github.io/snakemake-workflow-catalog/docs/workflows/cbib/SpaceBlocks.html)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7529821251586990080](https://www.linkedin.com/feed/update/urn:li:share:7529821251586990080)

#### SpaceTrooper
SpaceTrooper is a technology-independent, data-driven quality control framework that computes an integrated per-cell quality score without fixed thresholds.
- Paper: [https://doi.org/10.64898/2025.12.24.696336](https://doi.org/10.64898/2025.12.24.696336)
- Code: [https://github.com/bicciatolab/bicciatolab_data](https://github.com/bicciatolab/bicciatolab_data)
- R package: [https://bioconductor.org/packages/SpaceTrooper/](https://bioconductor.org/packages/SpaceTrooper/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7482454134877569025](https://www.linkedin.com/feed/update/urn:li:share:7482454134877569025)

#### troutpy
Python package to quantify and analyze unassigned RNA and extrasomatic organization in spatial transcriptomics.
- Code: [https://github.com/theislab/troutpy](https://github.com/theislab/troutpy)
- Paper: [https://doi.org/10.64898/2025.12.07.692889](https://doi.org/10.64898/2025.12.07.692889)
- Website: [https://troutpy.readthedocs.io/en/latest/](https://troutpy.readthedocs.io/en/latest/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7414229615172530179](https://www.linkedin.com/feed/update/urn:li:ugcPost:7414229615172530179)

### Cell Segmentation

#### CellSAM
Foundation model for automated cell segmentation integrating SAM with a transformer-based detector.
- Code: [https://github.com/vanvalenlab/cellsam](https://github.com/vanvalenlab/cellsam)
- Paper: [https://doi.org/10.1038/s41592-025-02879-w](https://doi.org/10.1038/s41592-025-02879-w)
- Website: [https://cellsam.deepcell.org](https://cellsam.deepcell.org)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7420028546909212673](https://www.linkedin.com/feed/update/urn:li:share:7420028546909212673)

#### TENGU
Transcriptomic-first segmentation and probabilistic cell-simulation toolkit for Visium HD, using StarDist-based primary calls with H&E secondary refinement to preserve intercellular spaces and reassign transcripts in difficult regions.
- Code: [https://github.com/visanuwan/TENGU](https://github.com/visanuwan/TENGU)
- Paper: [https://doi.org/10.64898/2026.04.24.720489](https://doi.org/10.64898/2026.04.24.720489)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7462499144172154880](https://www.linkedin.com/feed/update/urn:li:share:7462499144172154880)

### Spatial Cell Type Annotation

#### DeepScence
Deep learning framework designed to identify senescent cells across single-cell and spatial transcriptomics
- Paper: [https://www.cell.com/cell-genomics/fulltext/S2666-979X(25)00291-5](https://www.cell.com/cell-genomics/fulltext/S2666-979X(25)00291-5)
- Code: [https://github.com/anthony-qu/DeepScence](https://github.com/anthony-qu/DeepScence)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7401984074699018241](https://www.linkedin.com/feed/update/urn:li:share:7401984074699018241)

#### Focus
Semi-supervised graph contrastive learning method that enhances cell-type annotation in spatial transcriptomics by constructing gene neighborhood networks at subcellular resolution.
- Paper: [https://academic.oup.com/bib/article/26/1/bbaf020/7990577](https://academic.oup.com/bib/article/26/1/bbaf020/7990577)
- Code: [https://github.com/OmicsML/focus](https://github.com/OmicsML/focus)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7188840457957765120/](https://www.linkedin.com/feed/update/urn:li:share:7188840457957765120/)

#### SpaHE-Infil
Multimodal Random Forest framework trained on spatial transcriptomics + H&E to decode spatial immune/stromal infiltration and identify 12 tumor-microenvironment cell types directly from routine H&E slides, without sequencing-dependent deconvolution.
- Code: [https://github.com/FangWangLab/SpaHE-Infil](https://github.com/FangWangLab/SpaHE-Infil)
- Paper: [https://doi.org/10.1016/j.isci.2026.115155](https://doi.org/10.1016/j.isci.2026.115155)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7461314838435237889](https://www.linkedin.com/feed/update/urn:li:share:7461314838435237889)

### Spatial Differential Expression

#### Niche-DE & Niche-LR
Paired statistical methods: Niche-DE identifies cell-type-specific niche-associated differentially expressed genes; Niche-LR uncovers ligand-receptor signaling driving niche-differential expression.
- Paper: [https://link.springer.com/article/10.1186/s13059-023-03159-6](https://link.springer.com/article/10.1186/s13059-023-03159-6)
- Code: [https://kaishumason.github.io/NicheDE/](https://kaishumason.github.io/NicheDE/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7159935749318942720/](https://www.linkedin.com/feed/update/urn:li:share:7159935749318942720/)

### Spatially Variable Genes, Gene Prediction & Resolution Enhancement

#### BatchSVG
BatchSVG is a method to identify spatially variable genes biased by known technical or batch effects in spatially resolved transcriptomics data.
- Paper: [https://academic.oup.com/bioinformatics/advance-article/doi/10.1093/bioinformatics/btag522/8735831?login=false](https://academic.oup.com/bioinformatics/advance-article/doi/10.1093/bioinformatics/btag522/8735831?login=false)
- Code: [https://github.com/kinnaryshah/BatchSVG-analyses](https://github.com/kinnaryshah/BatchSVG-analyses)
- R package: [https://bioconductor.org/packages/BatchSVG](https://bioconductor.org/packages/BatchSVG)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7500549882265444353](https://www.linkedin.com/feed/update/urn:li:ugcPost:7500549882265444353)

#### CORAL
CORAL is a deep generative model that integrates spatial omics modalities across resolutions to recover single-cell profiles and identify spatial domains.
- Paper: [https://www.nature.com/articles/s41588-026-02821-6](https://www.nature.com/articles/s41588-026-02821-6)
- Code: [https://github.com/zou-group/CORAL](https://github.com/zou-group/CORAL)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7533542267114926080](https://www.linkedin.com/feed/update/urn:li:ugcPost:7533542267114926080)

#### DeepSpot-M
DeepSpot-M is a multimodal foundation model that predicts spatial gene expression from routine H&E histology using biological-query embeddings.
- Paper: [https://www.medrxiv.org/content/10.64898/2026.06.19.26356060v1](https://www.medrxiv.org/content/10.64898/2026.06.19.26356060v1)
- Code: [https://github.com/ratschlab/DeepSpotM](https://github.com/ratschlab/DeepSpotM)
- Website: [https://huggingface.co/datasets/ratschlab/TCGA_virtual_spatial_transcriptomics_atlas](https://huggingface.co/datasets/ratschlab/TCGA_virtual_spatial_transcriptomics_atlas)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7509238131255123968](https://www.linkedin.com/feed/update/urn:li:share:7509238131255123968)

#### DGAT
Dual-graph attention model that infers spatial protein expression from transcriptomics.
- Code: [https://github.com/osmanbeyoglulab/DGAT/](https://github.com/osmanbeyoglulab/DGAT/)
- Paper: [https://doi.org/10.1101/2025.07.05.662121](https://doi.org/10.1101/2025.07.05.662121)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7433557046051897344](https://www.linkedin.com/feed/update/urn:li:share:7433557046051897344)

#### iSCALE
Framework designed to integrate multiple daughter captures and utilize H&E information from large tissue samples, enabling prediction of gene expression with near single-cell resolution across whole-slide tissues.
- Paper: [https://www.nature.com/articles/s41592-025-02770-8](https://www.nature.com/articles/s41592-025-02770-8)
- Code: [https://github.com/amesch441/iSCALE](https://github.com/amesch441/iSCALE)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7388281911498047488](https://www.linkedin.com/feed/update/urn:li:share:7388281911498047488)

#### minkiPy
Open-source Python library computing compact Minkowski-based morphological/topological "profiles" per gene from spatial transcriptomics transcript coordinates, compared via uncertainty-aware 2-Wasserstein distances to detect genes with spatial reorganisation independent of expression change.
- Code: [https://github.com/BAUDOTlab/minkiPy](https://github.com/BAUDOTlab/minkiPy)
- Paper: [https://doi.org/10.64898/2026.05.12.724373](https://doi.org/10.64898/2026.05.12.724373)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7475182721468907520](https://www.linkedin.com/feed/update/urn:li:ugcPost:7475182721468907520)

#### Phoenix
Latent flow-matching generative model predicting virtual spatial gene expression from routine H&E histology
- Paper: [https://www.biorxiv.org/content/10.64898/2026.04.25.720812v2](https://www.biorxiv.org/content/10.64898/2026.04.25.720812v2)
- Code: [https://github.com/peng-lab/phoenix](https://github.com/peng-lab/phoenix)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7465035866663546880](https://www.linkedin.com/feed/update/urn:li:share:7465035866663546880)

#### scLinear
A linear regression-based approach that predicts single-cell protein abundance based on RNA expression in unseen single-cell and spatial transcriptomics data.
- Paper: [https://www.nature.com/articles/s42003-024-05958-4](https://www.nature.com/articles/s42003-024-05958-4)
- Code: [https://github.com/DanHanh/scLinear](https://github.com/DanHanh/scLinear)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7177682937474138112/](https://www.linkedin.com/feed/update/urn:li:share:7177682937474138112/)

#### scResolve
Deep-learning method recovering single-cell gene expression profiles from multi-cellular-resolution spatial transcriptomics measurements, mapping expression to individual pixels/cells in tissue images.
- Paper: [https://www.biorxiv.org/content/10.1101/2023.12.18.572269v1.full](https://www.biorxiv.org/content/10.1101/2023.12.18.572269v1.full)
- Code: [https://github.com/chenhcs/scResolve](https://github.com/chenhcs/scResolve)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7154004722020986880/](https://www.linkedin.com/feed/update/urn:li:share:7154004722020986880/)

#### SpaIM
Model that leverages scRNA-seq to perform gene imputation for spatial transcriptomics
- Paper: [https://www.nature.com/articles/s41467-025-63185-9](https://www.nature.com/articles/s41467-025-63185-9)
- Code: [https://github.com/QSong-github/SpaIM](https://github.com/QSong-github/SpaIM)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7378855879493795840](https://www.linkedin.com/feed/update/urn:li:share:7378855879493795840)

#### Thor
Thor enables cell-level spatial transcriptomics analysis by integrating histology and transcriptomic information through an anti-shrinking Markov diffusion method. 
- Paper: [https://www.nature.com/articles/s41467-025-62593-1](https://www.nature.com/articles/s41467-025-62593-1)
- Code: [https://github.com/GuangyuWangLab2021/Thor](https://github.com/GuangyuWangLab2021/Thor)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7364696622426914817](https://www.linkedin.com/feed/update/urn:li:share:7364696622426914817)

#### TISSUE
Integrates spatial and single-cell RNA-seq data, enhancing gene expression maps with calibrated uncertainty measures.
- Paper: [https://www.nature.com/articles/s41592-024-02184-y](https://www.nature.com/articles/s41592-024-02184-y)
- Code: [https://github.com/sunericd/TISSUE](https://github.com/sunericd/TISSUE)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7190639815099363328/](https://www.linkedin.com/feed/update/urn:li:share:7190639815099363328/)

### Spatial Domains & Tissue Architecture

#### BANKSY
Method for clustering spatial omics data.
- Paper: [https://www.nature.com/articles/s41588-024-01664-3](https://www.nature.com/articles/s41588-024-01664-3)
- Code: [https://github.com/prabhakarlab/Banksy](https://github.com/prabhakarlab/Banksy)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7195080573688672257/](https://www.linkedin.com/feed/update/urn:li:share:7195080573688672257/)

#### CellCharter
CellCharter is able to automatically identify spatial domains and offers a suite of approaches for cluster characterization and comparison.
- Paper: [https://www.nature.com/articles/s41588-023-01588-4](https://www.nature.com/articles/s41588-023-01588-4)
- Code: [https://github.com/CSOgroup/cellcharter](https://github.com/CSOgroup/cellcharter)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7143586032620404738/](https://www.linkedin.com/feed/update/urn:li:share:7143586032620404738/)

#### CORAL
CORAL is a deep generative model that integrates spatial omics modalities across resolutions to recover single-cell profiles and identify spatial domains.
- Paper: [https://www.nature.com/articles/s41588-026-02821-6](https://www.nature.com/articles/s41588-026-02821-6)
- Code: [https://github.com/zou-group/CORAL](https://github.com/zou-group/CORAL)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7533542267114926080](https://www.linkedin.com/feed/update/urn:li:ugcPost:7533542267114926080)

#### DEEP SPATIAL
DEEP SPATIAL is a generative framework that reconstructs continuous 3D tissue microenvironments from sparse 2D spatial omics slices.
- Paper: [https://doi.org/10.64898/2026.04.28.721395](https://doi.org/10.64898/2026.04.28.721395)
- Code: [https://github.com/yyh030806/DeepSpatial](https://github.com/yyh030806/DeepSpatial)
- Website: [https://yyh030806.github.io/DeepSpatial](https://yyh030806.github.io/DeepSpatial)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7477380709473583104](https://www.linkedin.com/feed/update/urn:li:share:7477380709473583104)

#### GraphBG
Unified and scalable framework for spatial domain detection across multi-slice and multi-modal spatial transcriptomics.
- Code: [https://github.com/CamiLQDTULab/GraphBG](https://github.com/CamiLQDTULab/GraphBG)
- Paper: [https://doi.org/10.64898/2026.03.28.715026](https://doi.org/10.64898/2026.03.28.715026)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7452013555245191171](https://www.linkedin.com/feed/update/urn:li:share:7452013555245191171)

#### Haruka
Spatially aware contrastive learning framework that jointly models salient and background spatial domains.
- Code: [https://github.com/nasunlab/Haruka](https://github.com/nasunlab/Haruka)
- Paper: [https://doi.org/10.64898/2025.12.08.693051](https://doi.org/10.64898/2025.12.08.693051)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7414667978975408129](https://www.linkedin.com/feed/update/urn:li:share:7414667978975408129)

#### jsPCA
jsPCA is a fast, scalable spatial-PCA method to identify spatial domains and spatially variable genes across multi-slice and multi-sample spatial transcriptomics.
- Paper: [https://doi.org/10.1101/2025.09.16.676466](https://doi.org/10.1101/2025.09.16.676466)
- Code: [https://github.com/VILLOUTREIXLab/jsPCA](https://github.com/VILLOUTREIXLab/jsPCA)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7490064342290415617](https://www.linkedin.com/feed/update/urn:li:share:7490064342290415617)

#### NicheCompass
End-to-end analysis of spatial multi-omics data, including spatial atlas building, niche identification & characterization, cell-cell communication inference and spatial reference mapping.
- Paper: [https://www.biorxiv.org/content/10.1101/2024.02.21.581428v3](https://www.biorxiv.org/content/10.1101/2024.02.21.581428v3)
- Code: [https://github.com/Lotfollahi-lab/nichecompass](https://github.com/Lotfollahi-lab/nichecompass)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7175749444720599040/](https://www.linkedin.com/feed/update/urn:li:share:7175749444720599040/)

#### SOAPy
Python Package for spatial domain analysis, spatial expression tendency, spatiotemporal expression patterns, and more.
- Paper: [https://link.springer.com/article/10.1186/s13059-025-03550-5](https://link.springer.com/article/10.1186/s13059-025-03550-5)
- Code: [https://github.com/LiHongCSBLab/SOAPy](https://github.com/LiHongCSBLab/SOAPy)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7150803747361746946/](https://www.linkedin.com/feed/update/urn:li:share:7150803747361746946/)

#### SPACEL
Python package of deep-learning-based methods for ST data analysis. Deconvolute cell type composition for each spot on single ST slice. Identify uniform spatial domains that are transcriptomically and spatially coherent across multiple ST slices. Stacks consecutive slices together to construct a three-dimensional (3D) alignment of the tissue
- Paper: [https://www.nature.com/articles/s41467-023-43220-3](https://www.nature.com/articles/s41467-023-43220-3)
- Code: [https://github.com/QuKunLab/SPACEL](https://github.com/QuKunLab/SPACEL)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7143193622753058816/](https://www.linkedin.com/feed/update/urn:li:share:7143193622753058816/)

#### SpaDo
Multi-slice spatial domain analysis.
- Paper: [https://link.springer.com/article/10.1186/s13059-024-03213-x](https://link.springer.com/article/10.1186/s13059-024-03213-x)
- Code: [https://github.com/bm2-lab/SpaDo](https://github.com/bm2-lab/SpaDo)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7183025142355136515/](https://www.linkedin.com/feed/update/urn:li:share:7183025142355136515/)

#### STID
STID is a standardized end-to-end spatial transcriptomics framework for infectious disease analysis.
- Paper: [https://doi.org/10.64898/2026.05.24.727492](https://doi.org/10.64898/2026.05.24.727492)
- Code: [https://github.com/YulongQin/STID](https://github.com/YulongQin/STID)
- Website: [https://yulongqin.github.io/STID/](https://yulongqin.github.io/STID/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7485329594657685504](https://www.linkedin.com/feed/update/urn:li:share:7485329594657685504)

#### TumorSPACE
Statistical method that infers spatial organization and hierarchical tissue groups from tumor transcriptomic profiles.
- Paper: [https://doi.org/10.1016/j.xcrm.2026.103013](https://doi.org/10.1016/j.xcrm.2026.103013)
- Code: [https://github.com/aramanlab/TumorSPACE.jl](https://github.com/aramanlab/TumorSPACE.jl)
- Code: [https://github.com/aramanlab/Behera_etal_2025](https://github.com/aramanlab/Behera_etal_2025)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7516141357178978305](https://www.linkedin.com/feed/update/urn:li:ugcPost:7516141357178978305)

### Histology-integrated Analysis

#### Cell Synergy
Mltimodal self-supervised learning (SSL) methods to align gene expression (GEX) and histopathology image (IMG) representations in spatial transcriptomics data.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.02.23.707420v3](https://www.biorxiv.org/content/10.64898/2026.02.23.707420v3)
- Code: [https://github.com/microsoft/cell_synergy](https://github.com/microsoft/cell_synergy)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7439346349935902720](https://www.linkedin.com/feed/update/urn:li:share:7439346349935902720)

#### DeepSpot-M
DeepSpot-M is a multimodal foundation model that predicts spatial gene expression from routine H&E histology using biological-query embeddings.
- Paper: [https://www.medrxiv.org/content/10.64898/2026.06.19.26356060v1](https://www.medrxiv.org/content/10.64898/2026.06.19.26356060v1)
- Code: [https://github.com/ratschlab/DeepSpotM](https://github.com/ratschlab/DeepSpotM)
- Website: [https://huggingface.co/datasets/ratschlab/TCGA_virtual_spatial_transcriptomics_atlas](https://huggingface.co/datasets/ratschlab/TCGA_virtual_spatial_transcriptomics_atlas)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7509238131255123968](https://www.linkedin.com/feed/update/urn:li:share:7509238131255123968)

#### HESTIA
Scalable multimodal framework fusing high-resolution spatial transcriptomics and H&E histology via a dual-autoencoder design to identify spatial domains, processing millions of bins on a single 24GB GPU where other multimodal methods fail.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.05.14.723098v1](https://www.biorxiv.org/content/10.64898/2026.05.14.723098v1)
- Code: Not shared in the bioRxiv paper
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7469770558386245632](https://www.linkedin.com/feed/update/urn:li:share:7469770558386245632)

#### SpaHDmap
Multimodal, interpretable dimension-reduction framework that integrates spatial transcriptomics and histology to produce high-resolution spatial metagenes.
- Code: [https://github.com/XiDsLab/SpaHDmap](https://github.com/XiDsLab/SpaHDmap)
- Paper: [https://doi.org/10.1038/s41556-025-01838-z](https://doi.org/10.1038/s41556-025-01838-z)
- Website: [https://spahdmap.readthedocs.io/en/latest/](https://spahdmap.readthedocs.io/en/latest/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7437167487823204352](https://www.linkedin.com/feed/update/urn:li:ugcPost:7437167487823204352)

### Spatial Cell–Cell Communication

#### BulkSignalR
Inferring ligand-receptor cellular networks from bulk and spatial transcriptomic datasets.
- Paper: [https://academic.oup.com/nar/article/51/10/4726/7152875?login=false](https://academic.oup.com/nar/article/51/10/4726/7152875?login=false)
- Code: [https://github.com/jcolinge/BulkSignalR](https://github.com/jcolinge/BulkSignalR)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7165604596042645504/](https://www.linkedin.com/feed/update/urn:li:share:7165604596042645504/)

#### CellChat
infers and analyzes cell-cell communication networks from single-cell RNA-sequencing (scRNA-seq) data within an easily interpretable framework. V2 includes direct incorporation of spatial locations of cells, if available, to infer spatially proximal cell-cell communication
- Paper: [https://www.nature.com/articles/s41596-024-01045-4](https://www.nature.com/articles/s41596-024-01045-4)
- Code: [https://github.com/jinworks/CellChat](https://github.com/jinworks/CellChat)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7132624063792857089/](https://www.linkedin.com/feed/update/urn:li:share:7132624063792857089/)

#### CellSTIC
CellSTIC is a framework that models spatial multi-omics cell-cell communication as hierarchical programs.
- Paper: [https://doi.org/10.64898/2026.05.27.728114](https://doi.org/10.64898/2026.05.27.728114)
- Paper: [https://doi.org/10.6084/m9.figshare.32311635](https://doi.org/10.6084/m9.figshare.32311635)
- Code: [https://github.com/xuyungang/CellSTIC](https://github.com/xuyungang/CellSTIC)
- Website: [https://drive.google.com/drive/folders/1vAYlhr8M8tNfU15lU30Z6uv-hj3jhpe7?usp=drive_link](https://drive.google.com/drive/folders/1vAYlhr8M8tNfU15lU30Z6uv-hj3jhpe7?usp=drive_link)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7483870967451176960](https://www.linkedin.com/feed/update/urn:li:share:7483870967451176960)

#### CytoSignal
CytoSignal is an R method that infers cellular-resolution ligand-receptor signaling and distinguishes contact-dependent versus diffusion-dependent interactions.
- Paper: [https://doi.org/10.1038/s41588-026-02624-9](https://doi.org/10.1038/s41588-026-02624-9)
- Code: [https://github.com/welch-lab/CytoSignal](https://github.com/welch-lab/CytoSignal)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7488237491519561728](https://www.linkedin.com/feed/update/urn:li:share:7488237491519561728)

#### CytoSignal & VeloCytoSignal
Tools for detecting static and dynamic cell-cell signaling at cellular resolution from spatial transcriptomic data.
- Paper: [https://www.nature.com/articles/s41588-026-02624-9](https://www.nature.com/articles/s41588-026-02624-9)
- Code: [https://github.com/welch-lab/CytoSignal](https://github.com/welch-lab/CytoSignal)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7179795355243319297/](https://www.linkedin.com/feed/update/urn:li:share:7179795355243319297/)

#### Niche-DE & Niche-LR
Paired statistical methods: Niche-DE identifies cell-type-specific niche-associated differentially expressed genes; Niche-LR uncovers ligand-receptor signaling driving niche-differential expression.
- Paper: [https://link.springer.com/article/10.1186/s13059-023-03159-6](https://link.springer.com/article/10.1186/s13059-023-03159-6)
- Code: [https://kaishumason.github.io/NicheDE/](https://kaishumason.github.io/NicheDE/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7159935749318942720/](https://www.linkedin.com/feed/update/urn:li:share:7159935749318942720/)

#### Renoir
End-to-end framework quantifying spatial ligand-target activity and inferring communication niches by combining cell-type abundances, receptor levels, gene entropy and mutual information with curated ligand-target priors from NicheNet/ConnectomeDB.
- Code: [https://github.com/Zafar-Lab/Renoir](https://github.com/Zafar-Lab/Renoir)
- Paper: [https://doi.org/10.1038/s41467-026-72388-7](https://doi.org/10.1038/s41467-026-72388-7)
- Website: [https://github.com/Zafar-Lab/Renoir-reproducibility](https://github.com/Zafar-Lab/Renoir-reproducibility)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7462870343964160001](https://www.linkedin.com/feed/update/urn:li:ugcPost:7462870343964160001)

#### SpaTRACE
Transformer-based spatiotemporal recurrent autoencoder jointly inferring intercellular signaling and gene regulatory networks from developmental spatial transcriptomics, modeling time-lagged TF/ligand-receptor dependencies along pseudotime with single-cell attribution.
- Code: [https://github.com/VariaanZhou/SpaTRACE](https://github.com/VariaanZhou/SpaTRACE)
- Paper: [https://doi.org/10.1101/2025.11.20.689569](https://doi.org/10.1101/2025.11.20.689569)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7461040543607779329](https://www.linkedin.com/feed/update/urn:li:ugcPost:7461040543607779329)

#### TRINUS
Self-supervised deep generative model deciphering cell-cell interaction "syntax" in spatial transcriptomics via a vector-quantized prototype codebook that decouples intrinsic lineage identity from extrinsic niche pressure, enabling in silico perturbation and niche engineering.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.05.18.725889v1](https://www.biorxiv.org/content/10.64898/2026.05.18.725889v1)
- Code: Not shared in the bioRxiv paper
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7471461699305431040](https://www.linkedin.com/feed/update/urn:li:share:7471461699305431040)

### Neighborhood & Microenvironment Analysis

#### CANVAS
CANVAS is an AI platform that infers tumor ecological habitats from routine H&E by learning from single-cell spatial proteomics.
- Paper: [https://www.cell.com/cell/fulltext/S0092-8674(26](https://www.cell.com/cell/fulltext/S0092-8674(26)
- Code: [https://github.com/lilab-stanford/CANVAS](https://github.com/lilab-stanford/CANVAS)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7492939750392180736](https://www.linkedin.com/feed/update/urn:li:ugcPost:7492939750392180736)

#### Celldega
Python and JavaScript toolkit for interactive visualization and neighborhood-level analysis of large spatial omics datasets.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.08.13.744672v2](https://www.biorxiv.org/content/10.64898/2026.08.13.744672v2)
- Code: [https://github.com/broadinstitute/celldega](https://github.com/broadinstitute/celldega)
- Website: [https://broadinstitute.github.io/celldega/](https://broadinstitute.github.io/celldega/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7529204846021869568](https://www.linkedin.com/feed/update/urn:li:share:7529204846021869568)

#### ClusToRa
ClusToRa is a niche-centric framework that identifies high-density cellular territories and quantifies cell-type recruitment using a fixed-position null model.
- Paper: [https://doi.org/10.64898/2026.05.23.727398](https://doi.org/10.64898/2026.05.23.727398)
- Code: [https://github.com/maringa780/ClusToRa](https://github.com/maringa780/ClusToRa)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7483528685317447680](https://www.linkedin.com/feed/update/urn:li:share:7483528685317447680)

#### CytoCommunity
Unsupervised and supervised discovery of tissue cellular neighborhoods from cell phenotypes.
- Paper: [https://www.nature.com/articles/s41592-023-02124-2](https://www.nature.com/articles/s41592-023-02124-2)
- Code: [https://github.com/tanlabcode/CytoCommunity](https://github.com/tanlabcode/CytoCommunity)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7163487148124397569/](https://www.linkedin.com/feed/update/urn:li:share:7163487148124397569/)

#### InterScale
Modular graph-transformer framework jointly modeling local and global cellular interactions in spatial transcriptomics, decomposing each cell's transcriptional state into intrinsic, neighborhood, and distal tissue-level contributions via a local GNN + multi-head transformer.
- Code: [https://github.com/theislab/interscale](https://github.com/theislab/interscale)
- Paper: [https://doi.org/10.64898/2026.05.07.723456](https://doi.org/10.64898/2026.05.07.723456)
- Website: [https://github.com/theislab/InterScale_reproducibility/](https://github.com/theislab/InterScale_reproducibility/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7475918447781122048](https://www.linkedin.com/feed/update/urn:li:share:7475918447781122048)

#### mc-ASTRA
Python framework that integrates molecular, compositional and spatial sample descriptors with probabilistic group factor analysis to identify interpretable multicellular tissue programs.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.09.18.752722v1](https://www.biorxiv.org/content/10.64898/2026.09.18.752722v1)
- Code: [https://github.com/saezlab/mc-ASTRA](https://github.com/saezlab/mc-ASTRA)
- Paper: [https://doi.org/10.5281/zenodo.22280030](https://doi.org/10.5281/zenodo.22280030)
- Tutorial: [https://saezlab.github.io/mc-astra/tutorials/](https://saezlab.github.io/mc-astra/tutorials/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7515770175376392192](https://www.linkedin.com/feed/update/urn:li:ugcPost:7515770175376392192)

#### netPCF
netPCF is a network-based, geometry-aware extension of the pair correlation function for analysing spatial organisation on complex biological domains.
- Paper: [https://doi.org/10.64898/2026.07.02.736020](https://doi.org/10.64898/2026.07.02.736020)
- Code: [https://github.com/joshwillmoore1/spacenet](https://github.com/joshwillmoore1/spacenet)
- Code: [https://github.com/joshwillmoore1/netPCF-analysis](https://github.com/joshwillmoore1/netPCF-analysis)
- Website: [https://www.spacenet-python.com](https://www.spacenet-python.com)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7498748874736709634](https://www.linkedin.com/feed/update/urn:li:ugcPost:7498748874736709634)

#### NicheCompass
End-to-end analysis of spatial multi-omics data, including spatial atlas building, niche identification & characterization, cell-cell communication inference and spatial reference mapping.
- Paper: [https://www.biorxiv.org/content/10.1101/2024.02.21.581428v3](https://www.biorxiv.org/content/10.1101/2024.02.21.581428v3)
- Code: [https://github.com/Lotfollahi-lab/nichecompass](https://github.com/Lotfollahi-lab/nichecompass)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7175749444720599040/](https://www.linkedin.com/feed/update/urn:li:share:7175749444720599040/)

#### pyTrance
pyTrance is an open-source Python framework to detect and quantify subcellular RNA co-localization from imaging-based spatial transcriptomics data.
- Paper: [https://doi.org/10.64898/2026.05.07.723470](https://doi.org/10.64898/2026.05.07.723470)
- Code: [https://github.com/rajewsky-lab/pytrance/](https://github.com/rajewsky-lab/pytrance/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7477071664984547328](https://www.linkedin.com/feed/update/urn:li:share:7477071664984547328)

#### SCIMAP
SCIMAP is a scalable toolkit for analyzing spatial molecular data, suitable for large datasets involving millions of cells developed by Ajit Johnson Nirmal from Harvard Medical School.
- Paper: [https://joss.theoj.org/papers/10.21105/joss.06604#](https://joss.theoj.org/papers/10.21105/joss.06604#)
- Code: [https://github.com/labsyspharm/scimap](https://github.com/labsyspharm/scimap)
- Website: [https://scimap.xyz/](https://scimap.xyz/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7188418426577563648/](https://www.linkedin.com/feed/update/urn:li:share:7188418426577563648/)

#### SpaCEy
An explainable graph neural network that models single-cell spatial proteomics as tissue graphs to associate marker-level microenvironments with clinical outcomes.
- Paper: [https://doi.org/10.1038/s41467-026-77924-z](https://doi.org/10.1038/s41467-026-77924-z)
- Code: [https://github.com/saezlab/SpaCEy](https://github.com/saezlab/SpaCEy)
- Website: [https://doi.org/10.5281/zenodo.17710588](https://doi.org/10.5281/zenodo.17710588)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7517659105097031681](https://www.linkedin.com/feed/update/urn:li:share:7517659105097031681)

#### spatialproteomics
spatialproteomics is a Python package that provides an interoperable, end-to-end toolbox for highly multiplexed fluorescence imaging.
- Paper: [https://doi.org/10.1038/s41592-026-03155-1](https://doi.org/10.1038/s41592-026-03155-1)
- Code: [https://github.com/sagar87/spatialproteomics](https://github.com/sagar87/spatialproteomics)
- Code: [https://github.com/MeyerBender/spatialproteomics_bnhl](https://github.com/MeyerBender/spatialproteomics_bnhl)
- Website: [https://sagar87.github.io/spatialproteomics](https://sagar87.github.io/spatialproteomics)
- Website: [https://www.ebi.ac.uk/biostudies/bioimages/studies/S-BIAD2100](https://www.ebi.ac.uk/biostudies/bioimages/studies/S-BIAD2100)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7507542355042795520](https://www.linkedin.com/feed/update/urn:li:share:7507542355042795520)

#### SpatioMark
R package to identify changes in cell state relative to spatial associations.
- Paper: [https://academic.oup.com/bioinformatics/article/41/8/btaf409/8205670?login=false](https://academic.oup.com/bioinformatics/article/41/8/btaf409/8205670?login=false)
- Code: [https://bioconductor.org/packages/release/bioc/html/Statial.html](https://bioconductor.org/packages/release/bioc/html/Statial.html)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7364723107690954752](https://www.linkedin.com/feed/update/urn:li:share:7364723107690954752)

#### SPIAT & spaSim
SPIAT: An R toolkit for characterizing spatial patterns in multiplex tissue images, platform-agnostic and user-friendly. 
spaSim: A simulator for creating realistic tissue cell spatial patterns, perfect for testing spatial metrics
- Paper: [https://www.nature.com/articles/s41467-023-37822-0](https://www.nature.com/articles/s41467-023-37822-0)
- Code: [https://github.com/TrigosTeam/SPIAT](https://github.com/TrigosTeam/SPIAT)
- Code: [https://github.com/TrigosTeam/spaSim](https://github.com/TrigosTeam/spaSim)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7179372822400516096/](https://www.linkedin.com/feed/update/urn:li:share:7179372822400516096/)

### Spatiotemporal Dynamics

#### SOAPy
Python Package for spatial domain analysis, spatial expression tendency, spatiotemporal expression patterns, and more.
- Paper: [https://link.springer.com/article/10.1186/s13059-025-03550-5](https://link.springer.com/article/10.1186/s13059-025-03550-5)
- Code: [https://github.com/LiHongCSBLab/SOAPy](https://github.com/LiHongCSBLab/SOAPy)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7150803747361746946/](https://www.linkedin.com/feed/update/urn:li:share:7150803747361746946/)

#### SpaTRACE
Transformer-based spatiotemporal recurrent autoencoder jointly inferring intercellular signaling and gene regulatory networks from developmental spatial transcriptomics, modeling time-lagged TF/ligand-receptor dependencies along pseudotime with single-cell attribution.
- Code: [https://github.com/VariaanZhou/SpaTRACE](https://github.com/VariaanZhou/SpaTRACE)
- Paper: [https://doi.org/10.1101/2025.11.20.689569](https://doi.org/10.1101/2025.11.20.689569)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7461040543607779329](https://www.linkedin.com/feed/update/urn:li:ugcPost:7461040543607779329)

#### stVCR
Generative deep learning framework to reconstruct continuous spatiotemporal single-cell dynamics from time-series spatial transcriptomics snapshots.
- Paper: [https://www.nature.com/articles/s41592-026-03010-3](https://www.nature.com/articles/s41592-026-03010-3)
- Code: [https://github.com/QiangweiPeng/stVCR](https://github.com/QiangweiPeng/stVCR)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7449068901365223424](https://www.linkedin.com/feed/update/urn:li:share:7449068901365223424)

### Spatial Perturbation Modeling

#### CONCERT
Niche-aware generative model that predicts perturbation-induced gene expression responses in spatial transcriptomics.
- Code: [https://github.com/mims-harvard/CONCERT](https://github.com/mims-harvard/CONCERT)
- Paper: [https://doi.org/10.1101/2025.11.08.686890](https://doi.org/10.1101/2025.11.08.686890)
- LinkedIn posts:
  - [https://www.linkedin.com/feed/update/urn:li:share:7411692887697932288](https://www.linkedin.com/feed/update/urn:li:share:7411692887697932288)
  - [https://www.linkedin.com/feed/update/urn:li:ugcPost:7521229898368208896](https://www.linkedin.com/feed/update/urn:li:ugcPost:7521229898368208896)

#### Perturb-DBiT
Perturb-DBiT is a sequencing-based spatial functional genomics platform that co-barcodes total RNA and CRISPR sgRNAs in intact tissue sections using PAC and DC chemistries.
- Paper: [https://doi.org/10.1038/s41587-026-03127-y](https://doi.org/10.1038/s41587-026-03127-y)
- Code: [https://github.com/abaysoy/Perturb_DBiT](https://github.com/abaysoy/Perturb_DBiT)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7495476447105503233](https://www.linkedin.com/feed/update/urn:li:share:7495476447105503233)

#### TRINUS
Self-supervised deep generative model deciphering cell-cell interaction "syntax" in spatial transcriptomics via a vector-quantized prototype codebook that decouples intrinsic lineage identity from extrinsic niche pressure, enabling in silico perturbation and niche engineering.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.05.18.725889v1](https://www.biorxiv.org/content/10.64898/2026.05.18.725889v1)
- Code: Not shared in the bioRxiv paper
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7471461699305431040](https://www.linkedin.com/feed/update/urn:li:share:7471461699305431040)

### Spatial CNV & Clonal Inference

#### Numbat
Haplotype-aware CNV (Copy Number Variation) caller, specifically designed for single-cell and spatial transcriptomics data.
- Paper: [https://www.nature.com/articles/s41587-022-01468-y](https://www.nature.com/articles/s41587-022-01468-y)
- Code: [https://kharchenkolab.github.io/numbat/](https://kharchenkolab.github.io/numbat/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7131929204429864960/](https://www.linkedin.com/feed/update/urn:li:share:7131929204429864960/)

#### STGBench
STGBench is a spot-level sequencing simulation platform that generates paired spatial DNA and RNA outputs for multimodal benchmarking.
- Paper: [https://academic.oup.com/bib/article/27/4/bbag354/8728614](https://academic.oup.com/bib/article/27/4/bbag354/8728614)
- Code: [https://github.com/Icarus200110/STGBench](https://github.com/Icarus200110/STGBench)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7499365564520259584](https://www.linkedin.com/feed/update/urn:li:share:7499365564520259584)

### Multi-sample Spatial Integration

#### CORAL
CORAL is a deep generative model that integrates spatial omics modalities across resolutions to recover single-cell profiles and identify spatial domains.
- Paper: [https://www.nature.com/articles/s41588-026-02821-6](https://www.nature.com/articles/s41588-026-02821-6)
- Code: [https://github.com/zou-group/CORAL](https://github.com/zou-group/CORAL)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7533542267114926080](https://www.linkedin.com/feed/update/urn:li:ugcPost:7533542267114926080)

#### MGW
Metric-learning framework that aligns spatial multiomics datasets by learning modality-specific Riemannian pull-back metrics on a shared spatial base.
- Code: [https://github.com/raphael-group/MGW](https://github.com/raphael-group/MGW)
- Paper: [https://doi.org/10.64898/2025.12.09.693237](https://doi.org/10.64898/2025.12.09.693237)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7414955112600641536](https://www.linkedin.com/feed/update/urn:li:share:7414955112600641536)

#### SMAI
Computational framework for single-cell data. It features SMAI-test to statistically determine if two single-cell datasets should be integrated, and SMAI-align to preserve data structures without distortion during alignment. Also useful for spatial transcriptomics.
- Paper: [https://www.pnas.org/doi/10.1073/pnas.2313719121](https://www.pnas.org/doi/10.1073/pnas.2313719121)
- Code: [https://github.com/rongstat/SMAI](https://github.com/rongstat/SMAI)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7175152762924523520/](https://www.linkedin.com/feed/update/urn:li:share:7175152762924523520/)

#### SPACEL
Python package of deep-learning-based methods for ST data analysis. Deconvolute cell type composition for each spot on single ST slice. Identify uniform spatial domains that are transcriptomically and spatially coherent across multiple ST slices. Stacks consecutive slices together to construct a three-dimensional (3D) alignment of the tissue
- Paper: [https://www.nature.com/articles/s41467-023-43220-3](https://www.nature.com/articles/s41467-023-43220-3)
- Code: [https://github.com/QuKunLab/SPACEL](https://github.com/QuKunLab/SPACEL)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7143193622753058816/](https://www.linkedin.com/feed/update/urn:li:share:7143193622753058816/)

#### SpaDicer
SpaDicer is a unified deep-learning framework for joint pseudo-space reconstruction and cell-type deconvolution of spatial transcriptomics.
- Paper: [https://doi.org/10.1016/j.crmeth.2026.101465](https://doi.org/10.1016/j.crmeth.2026.101465)
- Paper: [https://doi.org/10.5281/zenodo.18919718](https://doi.org/10.5281/zenodo.18919718)
- Code: [https://github.com/hliulab/SpaDicer](https://github.com/hliulab/SpaDicer)
- Code: [https://github.com/QuKunLab/SpatialBenchmarking/tree/main/FigureData/Figure4](https://github.com/QuKunLab/SpatialBenchmarking/tree/main/FigureData/Figure4)
- Website: [http://spatial.libd.org/spatialLIBD/](http://spatial.libd.org/spatialLIBD/)
- Website: [https://zenodo.org/record/5511763#Y6kMduxBzUI](https://zenodo.org/record/5511763#Y6kMduxBzUI)
- Website: [https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE144240](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE144240)
- Website: [https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111672](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111672)
- Website: [https://data.mendeley.com/datasets/mbvhhf8m62/2](https://data.mendeley.com/datasets/mbvhhf8m62/2)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7485700782445604865](https://www.linkedin.com/feed/update/urn:li:share:7485700782445604865)

#### SpaMosaic
Modality agnostic graph and contrastive learning method for integrating spatial multi-omics and imputing missing modalities.
- Code: [https://github.com/JinmiaoChenLab/SpaMosaic/tree/main](https://github.com/JinmiaoChenLab/SpaMosaic/tree/main)
- Code: [https://github.com/JinmiaoChenLab/SpaMosaic/tree/SpaMosaic-reproduce](https://github.com/JinmiaoChenLab/SpaMosaic/tree/SpaMosaic-reproduce)
- Code: [https://zenodo.org/records/18946723](https://zenodo.org/records/18946723)
- Paper: [https://doi.org/10.1101/2024.10.02.616189](https://doi.org/10.1101/2024.10.02.616189)
- Paper: [https://doi.org/10.5281/zenodo.18402871](https://doi.org/10.5281/zenodo.18402871)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7453430392629600256](https://www.linkedin.com/feed/update/urn:li:share:7453430392629600256)

#### SpaWeaver
SpaWeaver is a graph-based framework to integrate weakly anchored spatial multi-omics and reconstruct in silico co-assayed spatial profiles.
- Paper: [https://doi.org/10.64898/2026.06.10.731246](https://doi.org/10.64898/2026.06.10.731246)
- Code: [https://github.com/KEAML-JLU/SpaWeaver](https://github.com/KEAML-JLU/SpaWeaver)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7491481117003407360](https://www.linkedin.com/feed/update/urn:li:share:7491481117003407360)

#### SPIRAL
Batch effect removing and coordinate alignment for spatially resolved transcriptomes.
- Paper: [https://link.springer.com/article/10.1186/s13059-023-03078-6](https://link.springer.com/article/10.1186/s13059-023-03078-6)
- Code: [https://github.com/guott15/SPIRAL#SpatialTranscriptomics](https://github.com/guott15/SPIRAL#SpatialTranscriptomics)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7135583287124631553/](https://www.linkedin.com/feed/update/urn:li:share:7135583287124631553/)

#### TOAST
Topography-aware optimal transport framework for aligning spatial omics data.
- Code: [https://github.com/cecca46/TOAST](https://github.com/cecca46/TOAST)
- Paper: [https://doi.org/10.1016/j.crmeth.2026.101373](https://doi.org/10.1016/j.crmeth.2026.101373)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7458778125741481984](https://www.linkedin.com/feed/update/urn:li:ugcPost:7458778125741481984)

### Visualization & Interactive Exploration

#### Celldega
Python and JavaScript toolkit for interactive visualization and neighborhood-level analysis of large spatial omics datasets.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.08.13.744672v2](https://www.biorxiv.org/content/10.64898/2026.08.13.744672v2)
- Code: [https://github.com/broadinstitute/celldega](https://github.com/broadinstitute/celldega)
- Website: [https://broadinstitute.github.io/celldega/](https://broadinstitute.github.io/celldega/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7529204846021869568](https://www.linkedin.com/feed/update/urn:li:share:7529204846021869568)

#### DEEP SPATIAL
DEEP SPATIAL is a generative framework that reconstructs continuous 3D tissue microenvironments from sparse 2D spatial omics slices.
- Paper: [https://doi.org/10.64898/2026.04.28.721395](https://doi.org/10.64898/2026.04.28.721395)
- Code: [https://github.com/yyh030806/DeepSpatial](https://github.com/yyh030806/DeepSpatial)
- Website: [https://yyh030806.github.io/DeepSpatial](https://yyh030806.github.io/DeepSpatial)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7477380709473583104](https://www.linkedin.com/feed/update/urn:li:share:7477380709473583104)

#### Giotto Suite
In the ever-evolving landscape of spatial omics technologies, the Giotto Suite emerges as a groundbreaking tool, reshaping our approach to molecular mapping and the exploration of gene regulation and cellular crosstalk. 
Following my previous post on Giotto (https://buff.ly/3TfipuU), I am excited to share the latest advancements in this innovative suite.
- Paper: [https://link.springer.com/article/10.1186/s13059-021-02286-2](https://link.springer.com/article/10.1186/s13059-021-02286-2)
- Paper: [https://genome.cshlp.org/content/31/10/1706](https://genome.cshlp.org/content/31/10/1706)
- Paper: [https://currentprotocols.onlinelibrary.wiley.com/doi/abs/10.1002/cpz1.405](https://currentprotocols.onlinelibrary.wiley.com/doi/abs/10.1002/cpz1.405)
- Code: [https://github.com/giotto-suite/Giotto](https://github.com/giotto-suite/Giotto)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7129770311176105984/](https://www.linkedin.com/feed/update/urn:li:share:7129770311176105984/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7140657068662853632/](https://www.linkedin.com/feed/update/urn:li:share:7140657068662853632/)

#### SCIMAP
SCIMAP is a scalable toolkit for analyzing spatial molecular data, suitable for large datasets involving millions of cells developed by Ajit Johnson Nirmal from Harvard Medical School.
- Paper: [https://joss.theoj.org/papers/10.21105/joss.06604#](https://joss.theoj.org/papers/10.21105/joss.06604#)
- Code: [https://github.com/labsyspharm/scimap](https://github.com/labsyspharm/scimap)
- Website: [https://scimap.xyz/](https://scimap.xyz/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7188418426577563648/](https://www.linkedin.com/feed/update/urn:li:share:7188418426577563648/)

#### SpatialClaw
SpatialClaw is an end-to-end LLM-agent autonomous ecosystem for unified spatial and multi-omics analysis via a conversational interface.
- Paper: [https://doi.org/10.64898/2026.05.21.723451](https://doi.org/10.64898/2026.05.21.723451)
- Code: [https://github.com/ShangBioLab/SpatialClaw](https://github.com/ShangBioLab/SpatialClaw)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7484990853938290688](https://www.linkedin.com/feed/update/urn:li:ugcPost:7484990853938290688)

#### spatialGE
R package for the visualization and analysis of spatially-resolved transcriptomics data.
- Paper: [https://academic.oup.com/bioinformatics/article/38/9/2645/6544582?login=false](https://academic.oup.com/bioinformatics/article/38/9/2645/6544582?login=false)
- Code: [https://github.com/FridleyLab/spatialGE](https://github.com/FridleyLab/spatialGE)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7142770927938834433/](https://www.linkedin.com/feed/update/urn:li:share:7142770927938834433/)

#### spatialproteomics
spatialproteomics is a Python package that provides an interoperable, end-to-end toolbox for highly multiplexed fluorescence imaging.
- Paper: [https://doi.org/10.1038/s41592-026-03155-1](https://doi.org/10.1038/s41592-026-03155-1)
- Code: [https://github.com/sagar87/spatialproteomics](https://github.com/sagar87/spatialproteomics)
- Code: [https://github.com/MeyerBender/spatialproteomics_bnhl](https://github.com/MeyerBender/spatialproteomics_bnhl)
- Website: [https://sagar87.github.io/spatialproteomics](https://sagar87.github.io/spatialproteomics)
- Website: [https://www.ebi.ac.uk/biostudies/bioimages/studies/S-BIAD2100](https://www.ebi.ac.uk/biostudies/bioimages/studies/S-BIAD2100)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7507542355042795520](https://www.linkedin.com/feed/update/urn:li:share:7507542355042795520)

#### stLearn
SPython toolkit for analyzing spatial transcriptomics data, combining gene expression with the physical location of cells and, when available, tissue morphology. It helps researchers understand where biological processes occur within tissues, including reconstructing spatial/temporal cell trajectories, identifying cell–cell interactions, and improving noisy or missing gene-expression measurements.
- Paper: [https://www.nature.com/articles/s41467-023-43120-6](https://www.nature.com/articles/s41467-023-43120-6)
- Code: [https://github.com/BiomedicalMachineLearning/stLearn](https://github.com/BiomedicalMachineLearning/stLearn)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7137380263487000576/](https://www.linkedin.com/feed/update/urn:li:share:7137380263487000576/)

### Simulation & Benchmarking

#### cadasSTre
cadasSTre benchmarks sequencing-based spatial transcriptomics platforms using standardized tissue references, processing and performance metrics.
- Paper: [https://doi.org/10.1038/s41592-024-02325-3](https://doi.org/10.1038/s41592-024-02325-3)
- Code: [https://github.com/YOU-k/cadasSTre](https://github.com/YOU-k/cadasSTre)
- Website: [https://genographix.com](https://genographix.com)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7533203542812045313](https://www.linkedin.com/feed/update/urn:li:share:7533203542812045313)

#### Imaging-based ST Platform Comparison (FFPE)
Systematic head-to-head comparison of CosMx, MERFISH and Xenium (unimodal and multimodal) imaging-based single-cell spatial transcriptomics platforms on FFPE tumor samples.
- Paper: [https://www.nature.com/articles/s41467-025-63414-1](https://www.nature.com/articles/s41467-025-63414-1)
- Code: [https://github.com/KChen-lab/ST_Comparison](https://github.com/KChen-lab/ST_Comparison)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7378820116454666240](https://www.linkedin.com/feed/update/urn:li:share:7378820116454666240)

#### SegTraQ
SegTraQ quantifies segmentation and transcript-assignment quality in spatial transcriptomics using complementary metrics on SpatialData objects for method evaluation and quality control.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.12.08.772380v1](https://www.biorxiv.org/content/10.64898/2026.12.08.772380v1)
- Code: [https://github.com/LazDaria/SegTraQ](https://github.com/LazDaria/SegTraQ)
- Website: [https://lazdaria.github.io/SegTraQ](https://lazdaria.github.io/SegTraQ)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7541538764934864896](https://www.linkedin.com/feed/update/urn:li:share:7541538764934864896)

#### SimSpace
Hierarchical spatial omics simulator using a factorized generative model that separates locations, phenotypes, and molecular profiles, with reference-free and reference-based modes to benchmark deconvolution and spatially-variable-gene methods. 
- Paper: [https://www.biorxiv.org/content/10.1101/2025.07.18.665587v3](https://www.biorxiv.org/content/10.1101/2025.07.18.665587v3)
- Code: [https://github.com/TianxiaoNYU/simspace](https://github.com/TianxiaoNYU/simspace)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7471998239664345088](https://www.linkedin.com/feed/update/urn:li:ugcPost:7471998239664345088)

#### Spatial Transcriptomics Technology Comparison (Tumor Cryosections)
Comparison of four imaging-based spatial transcriptomics methods (RNAscope HiPlex, Molecular Cartography, MERFISH/Merscope, Xenium) against sequencing-based Visium on tumor cryosections.
- Paper: [https://link.springer.com/article/10.1186/s13059-025-03624-4](https://link.springer.com/article/10.1186/s13059-025-03624-4)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7194306723208187905/](https://www.linkedin.com/feed/update/urn:li:share:7194306723208187905/)

#### SpatialBench
Benchmark resource with matched spatial transcriptomics and single-cell or single-nucleus reference data for comparing high-resolution spatial platforms and computational methods.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.04.29.721531v1.full](https://www.biorxiv.org/content/10.64898/2026.04.29.721531v1.full)
- Code: [https://github.com/ashsolano/SpatialBench](https://github.com/ashsolano/SpatialBench)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7511067927622615040](https://www.linkedin.com/feed/update/urn:li:ugcPost:7511067927622615040)

#### SpatialBenchmarking
Public technical reference providing datasets, code, and cross-platform benchmarks for spatial transcriptomics.
- Paper: [https://doi.org/10.1186/s13059-026-03937-y](https://doi.org/10.1186/s13059-026-03937-y)
- Code: [https://github.com/scervilla/SpatialBenchmarking](https://github.com/scervilla/SpatialBenchmarking)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7425946936127574017](https://www.linkedin.com/feed/update/urn:li:share:7425946936127574017)

#### spDDB
Comprehensive benchmarking framework evaluating 21 spatial deconvolution and 18 domain detection methods across tissues/technologies, introducing SynthST (a graph-attention-autoencoder simulator) and a bivariate Geary's C for more realistic benchmarking.
- Code: [https://github.com/Zafar-Lab/spDDB](https://github.com/Zafar-Lab/spDDB)
- Paper: [https://doi.org/10.64898/2026.05.11.724248](https://doi.org/10.64898/2026.05.11.724248)
- Website: [https://zafar-lab.github.io/spDDB_datasets.github.io/](https://zafar-lab.github.io/spDDB_datasets.github.io/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7472646021987241985](https://www.linkedin.com/feed/update/urn:li:ugcPost:7472646021987241985)

#### SPIAT & spaSim
SPIAT: An R toolkit for characterizing spatial patterns in multiplex tissue images, platform-agnostic and user-friendly. 
spaSim: A simulator for creating realistic tissue cell spatial patterns, perfect for testing spatial metrics
- Paper: [https://www.nature.com/articles/s41467-023-37822-0](https://www.nature.com/articles/s41467-023-37822-0)
- Code: [https://github.com/TrigosTeam/SPIAT](https://github.com/TrigosTeam/SPIAT)
- Code: [https://github.com/TrigosTeam/spaSim](https://github.com/TrigosTeam/spaSim)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7179372822400516096/](https://www.linkedin.com/feed/update/urn:li:share:7179372822400516096/)

#### STEAM
Framework to evaluate clustering results in spatial omics.
- Paper: [https://doi.org/10.1093/bib/bbaf570](https://doi.org/10.1093/bib/bbaf570)
- Code: [https://github.com/fanzhanglab/STEAM](https://github.com/fanzhanglab/STEAM)
- LinkedIn post: [https://academic.oup.com/bib/article/26/5/bbaf570/8307352?login=false](https://academic.oup.com/bib/article/26/5/bbaf570/8307352?login=false)

---

#### STGBench
STGBench is a spot-level sequencing simulation platform that generates paired spatial DNA and RNA outputs for multimodal benchmarking.
- Paper: [https://academic.oup.com/bib/article/27/4/bbag354/8728614](https://academic.oup.com/bib/article/27/4/bbag354/8728614)
- Code: [https://github.com/Icarus200110/STGBench](https://github.com/Icarus200110/STGBench)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7499365564520259584](https://www.linkedin.com/feed/update/urn:li:share:7499365564520259584)

## Single-cell & Spatial Integration

### Deconvolution

#### cellGeometry
R package implementing non-negative geometric deconvolution (NGD) for ultra-fast reference-based deconvolution of bulk RNA-Seq using single-cell RNA-Seq data.
- Paper: [https://www.nature.com/articles/s41467-026-75762-7](https://www.nature.com/articles/s41467-026-75762-7)
- Code: [https://github.com/myles-lewis/cellGeometry](https://github.com/myles-lewis/cellGeometry)
- Code: [https://cran.r-project.org/package=cellGeometry](https://cran.r-project.org/package=cellGeometry)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7434272904227311617](https://www.linkedin.com/feed/update/urn:li:share:7434272904227311617)

#### DeepDETAILS
DeepDETAILS is a quasi-supervised deep learning framework that reconstructs cell-type-specific regulatory signals at base-pair resolution from bulk sequencing using sc/snATAC-seq reference libraries.
- Paper: [https://doi.org/10.1101/2025.04.02.646189](https://doi.org/10.1101/2025.04.02.646189)
- Code: [https://github.com/haiyuan-yu-lab/DeepDETAILS](https://github.com/haiyuan-yu-lab/DeepDETAILS)
- Code: [https://github.com/haiyuan-yu-lab/DeepDETAILS-analysis](https://github.com/haiyuan-yu-lab/DeepDETAILS-analysis)
- Website: [https://details.yulab.org](https://details.yulab.org)
- LinkedIn posts:
  - [https://www.linkedin.com/feed/update/urn:li:share:7507851392582201344](https://www.linkedin.com/feed/update/urn:li:share:7507851392582201344)
  - [https://www.linkedin.com/feed/update/urn:li:share:7500921069436903424](https://www.linkedin.com/feed/update/urn:li:share:7500921069436903424)
  - [https://www.linkedin.com/feed/update/urn:li:share:7498384351710085120](https://www.linkedin.com/feed/update/urn:li:share:7498384351710085120)

#### DeMixNB
A semi-reference-based deconvolution method that models sparse tumor and non-tumor RNA counts with separate negative binomial distributions to estimate tumor transcript proportions.
- Paper: [https://link.springer.com/article/10.1186/s13059-026-04234-4](https://link.springer.com/article/10.1186/s13059-026-04234-4)
- Code: [https://github.com/wwylab/DeMixT/tree/develop](https://github.com/wwylab/DeMixT/tree/develop)
- R package: [https://www.bioconductor.org/packages/release/bioc/html/DeMixT.html](https://www.bioconductor.org/packages/release/bioc/html/DeMixT.html)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7519042742077800448](https://www.linkedin.com/feed/update/urn:li:share:7519042742077800448)

#### DeOPUS
Reference-based method estimates cell-type proportions in bulk RNA-seq using a variance-moderated power transformation with shrinkage and constrained unmixing.
- Paper: [https://academic.oup.com/bib/article/27/5/bbag524/8836535](https://academic.oup.com/bib/article/27/5/bbag524/8836535)
- Code: [https://github.com/tinnlab/DeOPUS](https://github.com/tinnlab/DeOPUS)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7520519964303368194](https://www.linkedin.com/feed/update/urn:li:share:7520519964303368194)

#### Dual Simplex
Framework that casts Non-negative matrix factorization (NMF) and deconvolution as joint identification of complementary simplexes in feature and sample spaces.
- Paper: [https://link.springer.com/article/10.1186/s13059-025-03910-1](https://link.springer.com/article/10.1186/s13059-025-03910-1)
- Code: [https://github.com/artyomovlab/dualsimplex](https://github.com/artyomovlab/dualsimplex)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7425561762709798912](https://www.linkedin.com/feed/update/urn:li:share:7425561762709798912)

#### FlashDeconv
Spatial transcriptomics deconvolution framework combining leverage-score-based structure-preserving sketching with sparse graph Laplacian regularization.
- Paper: [https://www.biorxiv.org/content/10.64898/2025.12.22.696108v4](https://www.biorxiv.org/content/10.64898/2025.12.22.696108v4)
- Code: [https://github.com/cafferychen777/flashdeconv](https://github.com/cafferychen777/flashdeconv)
- Code: [https://github.com/cafferychen777/flashdeconv-reproducibility](https://github.com/cafferychen777/flashdeconv-reproducibility)
- LinkedIn posts:
  - [https://www.linkedin.com/feed/update/urn:li:share:7451704513482235904](https://www.linkedin.com/feed/update/urn:li:share:7451704513482235904)
  - [https://www.linkedin.com/feed/update/urn:li:share:7484145275108999168](https://www.linkedin.com/feed/update/urn:li:share:7484145275108999168)

#### omnideconv
R package for using and benchmarking single-cell-informed deconvolution of bulk RNA-seq data.
- Paper: [https://doi.org/10.1186/s13059-026-03955-w](https://link.springer.com/article/10.1186/s13059-026-03955-w)
- Code: [https://github.com/omnideconv/omnideconv](https://github.com/omnideconv/omnideconv)
- Website: [https://omnideconv.org/](https://omnideconv.org/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7436093806825017344](https://www.linkedin.com/feed/update/urn:li:ugcPost:7436093806825017344)

#### Rectangle
Rectangle is a multiscale, single-cell-informed framework for deconvolving bulk and spot-based spatial RNA-seq data.
- Paper: [https://doi.org/10.64898/2026.07.07.736950](https://doi.org/10.64898/2026.07.07.736950)
- Code: [https://github.com/ComputationalBiomedicineGroup/Rectangle](https://github.com/ComputationalBiomedicineGroup/Rectangle)
- Code: [https://github.com/ComputationalBiomedicineGroup/rectangle_paper](https://github.com/ComputationalBiomedicineGroup/rectangle_paper)
- Tutorial: [https://rectanglepy.readthedocs.io/](https://rectanglepy.readthedocs.io/)
- LinkedIn posts:
  - [https://www.linkedin.com/feed/update/urn:li:share:7507005907567034368](https://www.linkedin.com/feed/update/urn:li:share:7507005907567034368)
  - [https://www.linkedin.com/feed/update/urn:li:share:7497365386976288769](https://www.linkedin.com/feed/update/urn:li:share:7497365386976288769)

#### RETROFIT
Unsupervised Bayesian framework for *reference-free* deconvolution of spatial transcriptomics, factorizing ST counts into latent cell-type expression and spatial proportions via hierarchical Bayesian modeling; single-cell references are only needed post hoc to label components. 
- Paper: [https://www.nature.com/articles/s41467-026-74928-7](https://www.nature.com/articles/s41467-026-74928-7)
- Code: [https://bioconductor.org/packages/retrofit/](https://bioconductor.org/packages/retrofit/)
- Code: [https://github.com/qunhualilab/retrofit-scripts](https://github.com/qunhualilab/retrofit-scripts)
- LinkedIn posts:
  - [https://www.linkedin.com/feed/update/urn:li:share:7471187399113539584](https://www.linkedin.com/feed/update/urn:li:share:7471187399113539584)
  - [https://www.linkedin.com/feed/update/urn:li:ugcPost:7502747985378713600](https://www.linkedin.com/feed/update/urn:li:ugcPost:7502747985378713600)

#### scSemiProfiler
Combines deep generative models and active learning to economically generate single-cell data for biological studies. Two modes: Bulk Deconvolution & Semi-profile a Cohort
- Paper: [https://www.nature.com/articles/s41467-024-50150-1](https://www.nature.com/articles/s41467-024-50150-1)
- Code: [https://github.com/mcgilldinglab/scSemiProfiler](https://github.com/mcgilldinglab/scSemiProfiler)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7138120241938698240/](https://www.linkedin.com/feed/update/urn:li:share:7138120241938698240/)

#### scTREND
Deep generative framework that integrates single-cell latent representations from a VAE with bulk-level cell-type proportions and hazard coefficients. Computates patient-level risk scores and identifies cell populations whose prognostic impact dynamically changes across time and clinical conditions
- Paper: [https://www.biorxiv.org/content/10.64898/2026.01.26.701686v1](https://www.biorxiv.org/content/10.64898/2026.01.26.701686v1)
- Code: [https://github.com/R301Carbine/scTREND](https://github.com/R301Carbine/scTREND)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7434630778753331200](https://www.linkedin.com/feed/update/urn:li:share:7434630778753331200)

#### SPACEL
Python package of deep-learning-based methods for ST data analysis. Deconvolute cell type composition for each spot on single ST slice. Identify uniform spatial domains that are transcriptomically and spatially coherent across multiple ST slices. Stacks consecutive slices together to construct a three-dimensional (3D) alignment of the tissue
- Paper: [https://www.nature.com/articles/s41467-023-43220-3](https://www.nature.com/articles/s41467-023-43220-3)
- Code: [https://github.com/QuKunLab/SPACEL](https://github.com/QuKunLab/SPACEL)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7143193622753058816/](https://www.linkedin.com/feed/update/urn:li:share:7143193622753058816/)

#### SpaRank
SpaRank is a transferable spatial-omics deconvolution framework that represents each spot as ranked marker features and uses Transformer pretraining for robust, multimodal, and efficient deconvolution.
- Paper: [https://doi.org/10.64898/2026.05.09.723936](https://doi.org/10.64898/2026.05.09.723936)
- Code: [https://github.com/XiHuYan/SpaRank](https://github.com/XiHuYan/SpaRank)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7478455190254202880](https://www.linkedin.com/feed/update/urn:li:share:7478455190254202880)

#### STRIDE
Decompose cell types from spatial mixtures by leveraging topic profiles trained from single-cell transcriptomics. STRIDE also provides several downstream analysis functions, including (1) signature (i.e., topic) detection and visualization, (2) spatial clustering and domain identification based on neighborhood cell populations and (3) reconstruction of three-dimensional architecture from sequential ST slides of the same tissue.
- Paper: [https://academic.oup.com/nar/article/50/7/e42/6543547?login=false](https://academic.oup.com/nar/article/50/7/e42/6543547?login=false)
- Code: [https://github.com/wanglabtongji/STRIDE](https://github.com/wanglabtongji/STRIDE)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7136247865462390784/](https://www.linkedin.com/feed/update/urn:li:share:7136247865462390784/)

#### Sweetwater
Autoencoder that deconvolves bulk expression using multiple reference classes with built-in interpretability.
- Paper: [https://academic.oup.com/nar/article/53/16/gkaf821/8245224?login=false](https://academic.oup.com/nar/article/53/16/gkaf821/8245224?login=false)
- Code: [https://github.com/ML4BM-Lab/Sweetwater](https://github.com/ML4BM-Lab/Sweetwater)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7378844403613810688](https://www.linkedin.com/feed/update/urn:li:share:7378844403613810688)

### Spatial Cell Mapping & Reconstruction

#### Cell2space
Cell2space reconstructs the spatial organization of scRNA-seq cells by aligning them with spatial transcriptomics references and learning spatial affinities for stepwise, multi-scale cell placement.
- Paper: [https://doi.org/10.1093/bib/bbag531](https://doi.org/10.1093/bib/bbag531)
- Code: [https://github.com/SDU-Math-SunLab/Cell2space](https://github.com/SDU-Math-SunLab/Cell2space)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7523395420719448064](https://www.linkedin.com/feed/update/urn:li:share:7523395420719448064)

#### CytoSPACE
Map individual cells from a scRNA-seq atlas to their precise spatial locations within spatial transcriptomics datasets..
- Paper: [https://www.nature.com/articles/s41587-023-01697-9](https://www.nature.com/articles/s41587-023-01697-9)
- Code: [https://github.com/digitalcytometry/cytospace#SpatialTranscriptomics](https://github.com/digitalcytometry/cytospace#SpatialTranscriptomics)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7136625397055561731/](https://www.linkedin.com/feed/update/urn:li:share:7136625397055561731/)

#### scSpace
Reconstruction of cell pseudo space from single-cell RNA sequencing data.
- Paper: [https://www.nature.com/articles/s41467-023-38121-4](https://www.nature.com/articles/s41467-023-38121-4)
- Code: [https://github.com/ZJUFanLab/scSpace](https://github.com/ZJUFanLab/scSpace)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7180808529463676928/](https://www.linkedin.com/feed/update/urn:li:share:7180808529463676928/)

#### SpaIM
Model that leverages scRNA-seq to perform gene imputation for spatial transcriptomics
- Paper: [https://www.nature.com/articles/s41467-025-63185-9](https://www.nature.com/articles/s41467-025-63185-9)
- Code: [https://github.com/QSong-github/SpaIM](https://github.com/QSong-github/SpaIM)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7378855879493795840](https://www.linkedin.com/feed/update/urn:li:share:7378855879493795840)

#### SpatialScope
Integrating spatial and single-cell transcriptomics data leveraging deep generative models.
- Paper: [https://www.nature.com/articles/s41467-023-43629-w](https://www.nature.com/articles/s41467-023-43629-w)
- Code: [https://github.com/YangLabHKUST/SpatialScope](https://github.com/YangLabHKUST/SpatialScope)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7139925392278159362/](https://www.linkedin.com/feed/update/urn:li:share:7139925392278159362/)

#### TISSUE
Integrates spatial and single-cell RNA-seq data, enhancing gene expression maps with calibrated uncertainty measures.
- Paper: [https://www.nature.com/articles/s41592-024-02184-y](https://www.nature.com/articles/s41592-024-02184-y)
- Code: [https://github.com/sunericd/TISSUE](https://github.com/sunericd/TISSUE)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7190639815099363328/](https://www.linkedin.com/feed/update/urn:li:share:7190639815099363328/)

### Reference-guided Spatial Segmentation & Annotation

#### CellART
Framework integrating staining images, high-resolution spatial transcriptomics, and scRNA-seq references to jointly segment cells and annotate cell types.
- Paper: [https://www.nature.com/articles/s43588-026-01054-1](https://www.nature.com/articles/s43588-026-01054-1)
- Code: [https://github.com/YangLabHKUST/CellART](https://github.com/YangLabHKUST/CellART)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7526303369993441280](https://www.linkedin.com/feed/update/urn:li:share:7526303369993441280)

### Benchmarking & Method Evaluation

#### IntegrateRigor
Annotation-free, method-agnostic framework optimizing integration of single-cell and spatial transcriptomics for reliable cell identity recovery, using a per-gene batch stability score and embedding metrics (BAS/CIS) to tune hyperparameters without labels.
- Paper: [https://doi.org/10.64898/2026.05.14.725078](https://doi.org/10.64898/2026.05.14.725078)
- Code: [https://github.com/zhiqianZ/IntegrateRigor](https://github.com/zhiqianZ/IntegrateRigor)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7476260828082577408](https://www.linkedin.com/feed/update/urn:li:share:7476260828082577408)

#### Spatial Deconvolution Benchmark in Cardiorenal Disease
Benchmark study comparing spatial transcriptomics deconvolution methods for resolving mixed cell-type signals within spots.
- Paper: [https://www.frontiersin.org/journals/bioinformatics/articles/10.3389/fbinf.2024.1352594/full](https://www.frontiersin.org/journals/bioinformatics/articles/10.3389/fbinf.2024.1352594/full)
- Code: [https://github.com/albanobel/Deconvolution-for-ST-in-Cardiorenal-Disease](https://github.com/albanobel/Deconvolution-for-ST-in-Cardiorenal-Disease)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7155137648574017536/](https://www.linkedin.com/feed/update/urn:li:share:7155137648574017536/)

#### spDDB
Comprehensive benchmarking framework evaluating 21 spatial deconvolution and 18 domain detection methods across tissues/technologies, introducing SynthST (a graph-attention-autoencoder simulator) and a bivariate Geary's C for more realistic benchmarking.
- Code: [https://github.com/Zafar-Lab/spDDB](https://github.com/Zafar-Lab/spDDB)
- Paper: [https://doi.org/10.64898/2026.05.11.724248](https://doi.org/10.64898/2026.05.11.724248)
- Website: [https://zafar-lab.github.io/spDDB_datasets.github.io/](https://zafar-lab.github.io/spDDB_datasets.github.io/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7472646021987241985](https://www.linkedin.com/feed/update/urn:li:ugcPost:7472646021987241985)

---

## Foundation Models & LLMs

### Single-cell Foundation Models

#### ALiAS
Embeds single-cell expression profiles, metadata and biomedical text in a shared semantic space for functional cell-state analysis.
- Paper: [https://link.springer.com/article/10.1186/s13059-026-04353-y](https://link.springer.com/article/10.1186/s13059-026-04353-y)
- Code: [https://github.com/MariaKrissmer/alias](https://github.com/MariaKrissmer/alias)
- Website: [https://zenodo.org/records/24083771](https://zenodo.org/records/24083771)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7539351670149812224](https://www.linkedin.com/feed/update/urn:li:share:7539351670149812224)

#### Cell2Sentence (C2S-Scale)
Cell2Sentence (C2S) framework represents scRNA-seq profiles as textual “cell sentences,” to train Large Language Models (LLMs) on a corpus comprising over one billion tokens of transcriptomic data, biological text, and metadata. Scaling the model to 27 billion parameters yields consistent improvements in predictive and generative capabilities and supports advanced downstream tasks that require synthesis of information across multi-cellular contexts. The C2S-Scale models were developed in collaboration with Google Research and Google DeepMind.
- Paper: [https://www.biorxiv.org/content/10.1101/2023.09.11.557287v4](https://www.biorxiv.org/content/10.1101/2023.09.11.557287v4)
- Paper: [https://www.biorxiv.org/content/10.1101/2025.04.14.648850v4](https://www.biorxiv.org/content/10.1101/2025.04.14.648850v4)
- Code: [https://github.com/rahuldhodapkar/cell2sentence](https://github.com/rahuldhodapkar/cell2sentence)
- Code: [https://github.com/vandijklab/cell2sentence](https://github.com/vandijklab/cell2sentence)
- Website: [https://www.vandijklab.org/c2s-scale](https://www.vandijklab.org/c2s-scale)
- LinkedIn posts:
  - [https://www.linkedin.com/feed/update/urn:li:share:7189231282097119232/](https://www.linkedin.com/feed/update/urn:li:share:7189231282097119232/)
  - [https://www.linkedin.com/feed/update/urn:li:share:7395039389648822272](https://www.linkedin.com/feed/update/urn:li:share:7395039389648822272)

#### HEIMDALL
Unified, modular framework to dissect and redesign tokenization strategies for single-cell foundation models.
- Paper: [https://doi.org/10.1101/2025.11.09.687403](https://www.biorxiv.org/content/10.1101/2025.11.09.687403v3)
- Code: [https://github.com/ma-compbio-lab/Heimdall](https://github.com/ma-compbio-lab/Heimdall)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7459623707985190912](https://www.linkedin.com/feed/update/urn:li:ugcPost:7459623707985190912)

#### Nicheformer
Transformer-based foundation model that integrates single-cell and spatial transcriptomics to learn representations that capture microenvironmental context.
- Paper: [https://doi.org/10.1038/s41592-025-02814-z](https://doi.org/10.1038/s41592-025-02814-z)
- Code: [https://github.com/theislab/nicheformer/](https://github.com/theislab/nicheformer/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7393936369556979713](https://www.linkedin.com/feed/update/urn:li:share:7393936369556979713)

#### OmniCell
OmniCell is a tissue-contextual transcriptomic foundation model.
- Paper: [https://www.biorxiv.org/content/10.64898/2025.12.29.696804v3](https://www.biorxiv.org/content/10.64898/2025.12.29.696804v3)
- Code: [https://github.com/BGIResearch/omnicell](https://github.com/BGIResearch/omnicell)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7496212187472924672](https://www.linkedin.com/feed/update/urn:li:share:7496212187472924672)

#### PerturbGen
Generative encoder-decoder transformer foundation model pre-trained on ~107 million single-cell transcriptomes to predict how genetic perturbations reshape cellular trajectories across experimentally observed stages.
- Code: [https://github.com/Lotfollahi-lab/Perturbgen/](https://github.com/Lotfollahi-lab/Perturbgen/)
- Code: [https://github.com/Lotfollahi-lab/Perturbgen-reproducibility](https://github.com/Lotfollahi-lab/Perturbgen-reproducibility)
- Paper: [https://doi.org/10.64898/2026.03.04.709254](https://doi.org/10.64898/2026.03.04.709254)
- Website: [https://cellatlas.io/perturbgen](https://cellatlas.io/perturbgen)
- LinkedIn posts:
  - [https://www.linkedin.com/feed/update/urn:li:share:7447293957312655360](https://www.linkedin.com/feed/update/urn:li:share:7447293957312655360)
  - [https://www.linkedin.com/feed/update/urn:li:share:7493675442013507584](https://www.linkedin.com/feed/update/urn:li:share:7493675442013507584)

#### scConcept
Transformer-based contrastive learning framework for technology-agnostic single-cell embeddings that directly optimizes biologically meaningful cell representations.
- Paper: [https://www.biorxiv.org/content/10.1101/2025.10.14.682419v1](https://www.biorxiv.org/content/10.1101/2025.10.14.682419v1)
- Code: [https://github.com/theislab/scConcept](https://github.com/theislab/scConcept)
- LinkedIn posts:
  - [https://www.linkedin.com/feed/update/urn:li:share:7411331989456175105](https://www.linkedin.com/feed/update/urn:li:share:7411331989456175105)
  - [https://www.linkedin.com/feed/update/urn:li:share:7399447314400141312](https://www.linkedin.com/feed/update/urn:li:share:7399447314400141312)

#### scGPT
Foundation model for single-cell based on a generative pretrained transformer across a repository of over 33 million cells.
- Paper: [https://www.nature.com/articles/s41592-024-02201-0](https://www.nature.com/articles/s41592-024-02201-0)
- Code: [https://github.com/bowang-lab/scGPT](https://github.com/bowang-lab/scGPT)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7171762678040805376/](https://www.linkedin.com/feed/update/urn:li:share:7171762678040805376/)

#### scKGBERT
Knowledge-enhanced dual-encoder foundation model for single-cell transcriptomics.
- Paper: [https://doi.org/10.1186/s13059-025-03862-6](https://doi.org/10.1186/s13059-025-03862-6)
- Code: [https://huggingface.co/catly/scKGBERT](https://huggingface.co/catly/scKGBERT)
- Human fine-tuned: [https://huggingface.co/datasets/catly/scKGBERT-41M](https://huggingface.co/datasets/catly/scKGBERT-41M)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7417868814505242625](https://www.linkedin.com/feed/update/urn:li:share:7417868814505242625)

#### scMulan
Multitask generative pre-trained language model specifically designed for single-cell analysis.
- Paper: [https://www.biorxiv.org/content/10.1101/2024.01.25.577152v2](https://www.biorxiv.org/content/10.1101/2024.01.25.577152v2)
- Code: [https://github.com/SuperBianC/scMulan](https://github.com/SuperBianC/scMulan)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7165284495992971264/](https://www.linkedin.com/feed/update/urn:li:share:7165284495992971264/)

#### scPRINT-2
Next-generation single-cell foundation model trained on a 350M-cell multi-organism corpus and an additive benchmark.
- Paper: [https://doi.org/10.64898/2025.12.11.693702](https://doi.org/10.64898/2025.12.11.693702)
- Code: [https://github.com/cantinilab/scPRINT-2](https://github.com/cantinilab/scPRINT-2)
- Website: [https://cantinilab.github.io/scPRINT-2/](https://cantinilab.github.io/scPRINT-2/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7415332108090372096](https://www.linkedin.com/feed/update/urn:li:share:7415332108090372096)

#### scRM
Single-cell foundation model that learns from raw scRNA-seq reads using a hierarchical transformer spanning sequence fragments, molecules and cells.
- Paper: [https://doi.org/10.64898/2026.10.24.761590](https://doi.org/10.64898/2026.10.24.761590)
- Code: [https://github.com/altoslabs/scRM](https://github.com/altoslabs/scRM)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7527010228509376512](https://www.linkedin.com/feed/update/urn:li:share:7527010228509376512)

#### scUnify
Unified zero-shot inference framework that runs multiple single-cell RNA-seq foundation models from a standard AnnData object while automating environment setup, preprocessing, and tokenization.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.03.01.708392v2](https://www.biorxiv.org/content/10.64898/2026.03.01.708392v2)
- Code: [https://github.com/DHKim327/scUnify](https://github.com/DHKim327/scUnify)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7448342860413890560](https://www.linkedin.com/feed/update/urn:li:share:7448342860413890560)

#### Stack
Large-scale single-cell foundation model leveraging cellular context and in-context learning to generate cell embeddings and predict perturbations.
- Code: [https://github.com/ArcInstitute/stack](https://github.com/ArcInstitute/stack)
- Paper: [https://doi.org/10.64898/2026.01.09.698608](https://doi.org/10.64898/2026.01.09.698608)
- LinkedIn posts:
  - [https://www.linkedin.com/feed/update/urn:li:share:7421947190950055936](https://www.linkedin.com/feed/update/urn:li:share:7421947190950055936)
  - [https://www.linkedin.com/feed/update/urn:li:share:7491755419426619392](https://www.linkedin.com/feed/update/urn:li:share:7491755419426619392)

#### TranscriptFormer
Family of generative foundation models representing a cross-species generative cell atlas trained on up to 112 million cells spanning 1.53 billion years of evolution across 12 species.
- Paper: [https://www.science.org/doi/10.1126/science.aec8514](https://www.science.org/doi/10.1126/science.aec8514)
- Code: [https://github.com/czi-ai/transcriptformer](https://github.com/czi-ai/transcriptformer)
- LinkedIn posts:
  - [https://www.linkedin.com/feed/update/urn:li:share:7407721959964233728](https://www.linkedin.com/feed/update/urn:li:share:7407721959964233728)
  - [https://www.linkedin.com/feed/update/urn:li:ugcPost:7505623308118208513](https://www.linkedin.com/feed/update/urn:li:ugcPost:7505623308118208513)

#### TissueFormer
Extending single-cell foundation models to predict population-level phenotypes
- Paper: [https://link.springer.com/article/10.1186/s12859-026-06490-4](https://link.springer.com/article/10.1186/s12859-026-06490-4)
- Code: [https://github.com/ZadorLaboratory/TissueFormer](https://github.com/ZadorLaboratory/TissueFormer)
- LinkedIn posts:
  - [https://www.linkedin.com/posts/alfonso-saera-vila_population-level-phenotype-prediction-activity-7467572582360252416-Bjlj](https://www.linkedin.com/posts/alfonso-saera-vila_population-level-phenotype-prediction-activity-7467572582360252416-Bjlj)
  - [https://www.linkedin.com/feed/update/urn:li:ugcPost:7506701406561824768](https://www.linkedin.com/feed/update/urn:li:ugcPost:7506701406561824768)

#### UCE
UCE is a transformer-based foundation model that embeds single-cell RNA-seq profiles into a universal latent space enabling zero-shot integration, cross-species mapping and discovery.
- Paper: [https://doi.org/10.1038/s41586-026-10689-z](https://doi.org/10.1038/s41586-026-10689-z)
- Paper: [https://doi.org/10.5281/zenodo.19462110](https://doi.org/10.5281/zenodo.19462110)
- Code: [https://github.com/snap-stanford/uce](https://github.com/snap-stanford/uce)
- Code: [https://github.com/yhr91/uce_reproduce/tree/master](https://github.com/yhr91/uce_reproduce/tree/master)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7499091259081445377](https://www.linkedin.com/feed/update/urn:li:share:7499091259081445377)

#### USHER
EM-style framework that learns low-complexity transforms to map out-of-distribution foundation-model embeddings back into a reference embedding space without retraining.
- Code: [https://github.com/rohitsinghlab/USHER](https://github.com/rohitsinghlab/USHER)
- Paper: [https://www.biorxiv.org/content/10.1101/2025.11.20.689462v2](https://www.biorxiv.org/content/10.1101/2025.11.20.689462v2)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7412131265639849984](https://www.linkedin.com/feed/update/urn:li:share:7412131265639849984)

### Spatial Foundation Models

#### Nicheformer
Transformer-based foundation model that integrates single-cell and spatial transcriptomics to learn representations that capture microenvironmental context.
- Paper: [https://doi.org/10.1038/s41592-025-02814-z](https://doi.org/10.1038/s41592-025-02814-z)
- Code: [https://github.com/theislab/nicheformer/](https://github.com/theislab/nicheformer/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7393936369556979713](https://www.linkedin.com/feed/update/urn:li:share:7393936369556979713)

#### Novae
Graph-based, self-supervised foundation model for spatial transcriptomics.
- Paper: [https://www.nature.com/articles/s41592-025-02899-6](https://www.nature.com/articles/s41592-025-02899-6)
- Code: [https://github.com/MICS-Lab/novae](https://github.com/MICS-Lab/novae)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7410278548504064000](https://www.linkedin.com/feed/update/urn:li:share:7410278548504064000)

#### SpatialFusion
Lightweight multimodal foundation model for pathway-informed spatial niche mapping, built on frozen scGPT and UNI embeddings with a graph-convolutional masked autoencoder, showing strong zero-shot transfer across ovarian, breast, prostate and lung tissue.
- Code: [https://github.com/uhlerlab/spatialfusion](https://github.com/uhlerlab/spatialfusion)
- Paper: [https://doi.org/10.64898/2026.03.16.712056](https://doi.org/10.64898/2026.03.16.712056)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7466924804583936001](https://www.linkedin.com/feed/update/urn:li:share:7466924804583936001)

### Histopathology Foundation Models

#### Pathology Foundation Model Benchmark
Large evaluation of 19 histopathology foundation models as feature extractors across 13 cohorts, 6,818 patients and 9,528 slides for weakly-supervised computational pathology tasks.
- Paper: [https://doi.org/10.1038/s41551-025-01516-3](https://doi.org/10.1038/s41551-025-01516-3)
- Paper: [https://doi.org/10.5281/zenodo.15749283](https://doi.org/10.5281/zenodo.15749283)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7403721844370886659](https://www.linkedin.com/feed/update/urn:li:share:7403721844370886659)

### LLMs, Agents & Chat Assistants

#### CellAtria
Agentic AI system that uses an LLM to orchestrate pre‑vetted tools for end‑to‑end, dialogue‑driven, document‑to‑analysis automation of scRNA‑seq studies.
- Paper: [https://doi.org/10.1038/s44387-025-00064-0](https://doi.org/10.1038/s44387-025-00064-0)
- Code: [https://github.com/AstraZeneca/cellatria](https://github.com/AstraZeneca/cellatria)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7428098480088391680](https://www.linkedin.com/feed/update/urn:li:ugcPost:7428098480088391680)

#### CellTypeAI
CellTypeAI uses local LLMs with retrieval-augmented context to annotate pre-clustered scRNA-seq datasets within Scanpy workflows.
- Paper: [https://academic.oup.com/bioinformatics/article/42/Supplement_2/btag425/8767271](https://academic.oup.com/bioinformatics/article/42/Supplement_2/btag425/8767271)
- Code: [https://github.com/rhdaw/celltypeai](https://github.com/rhdaw/celltypeai)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7512894718230470657](https://www.linkedin.com/feed/update/urn:li:ugcPost:7512894718230470657)

#### CellVoyager
Agentic AI system that autonomously analyzes single-cell biological data and generates interpretable insights.
- Code: [https://github.com/zou-group/CellVoyager](https://github.com/zou-group/CellVoyager)
- Paper: [https://www.nature.com/articles/s41592-026-03029-6](https://www.nature.com/articles/s41592-026-03029-6)
- LinkedIn posts:
  - [https://www.linkedin.com/feed/update/urn:li:share:7443635631471235072](https://www.linkedin.com/feed/update/urn:li:share:7443635631471235072)
  - [https://www.linkedin.com/feed/update/urn:li:ugcPost:7506359009122324482](https://www.linkedin.com/feed/update/urn:li:ugcPost:7506359009122324482)

#### CellWhisperer
Multimodal AI that embeds transcriptomes and text to enable chat-based exploration of bulk and single-cell RNA-seq data.
- Paper: [https://www.nature.com/articles/s41587-025-02857-9](https://www.nature.com/articles/s41587-025-02857-9)
- Code: [https://github.com/epigen/cellwhisperer](https://github.com/epigen/cellwhisperer)
- Website: [https://cellwhisperer.bocklab.org](https://cellwhisperer.bocklab.org)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7419741414143512576](https://www.linkedin.com/feed/update/urn:li:share:7419741414143512576)

#### ChatSpatial
Schema-enforced, Model Context Protocol-driven platform for reproducible, cross-language spatial transcriptomics analysis.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.02.26.708361v3](https://www.biorxiv.org/content/10.64898/2026.02.26.708361v3)
- Code: [https://github.com/cafferychen777/ChatSpatial](https://github.com/cafferychen777/ChatSpatial)
- Website: [https://cafferyang.com/ChatSpatial/](https://cafferyang.com/ChatSpatial/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7440782056785276930](https://www.linkedin.com/feed/update/urn:li:share:7440782056785276930)

#### Context-dependent GRNs from Literature with LLMs
BERT-based literature-mining framework that builds quantitative, context-aware gene regulatory networks for disease- and cell-specific modeling.
- Paper: [https://academic.oup.com/bioinformatics/advance-article/doi/10.1093/bioinformatics/btag101/8499661](https://academic.oup.com/bioinformatics/advance-article/doi/10.1093/bioinformatics/btag101/8499661)
- Code: [https://github.com/okadalabipr/context-dependent-GRNs](https://github.com/okadalabipr/context-dependent-GRNs)
- Code: [https://github.com/okadalabipr/BioMathForge](https://github.com/okadalabipr/BioMathForge)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7441883050734555138](https://www.linkedin.com/feed/update/urn:li:share:7441883050734555138)

#### CyteType
AI-driven multi-agent framework enabling evidence-based cell annotation in single-cell transcriptomics.
- Paper: [https://www.biorxiv.org/content/10.1101/2025.11.06.686964v1](https://www.biorxiv.org/content/10.1101/2025.11.06.686964v1)
- Code: [https://github.com/NygenAnalytics/CyteType](https://github.com/NygenAnalytics/CyteType)
- Code: [https://github.com/NygenAnalytics/CyteTypeR](https://github.com/NygenAnalytics/CyteTypeR)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7398647413554458624](https://www.linkedin.com/feed/update/urn:li:share:7398647413554458624)

#### GPTAnno
Automated, ontology-tree-guided framework for uncertainty-aware hierarchical cell type annotation from gene expression matrices using GPT
- Paper: [https://www.biorxiv.org/content/10.1101/2025.11.27.690951v1](https://www.biorxiv.org/content/10.1101/2025.11.27.690951v1)
- Code: [https://github.com/yrsong001/GPTAnno](https://github.com/yrsong001/GPTAnno)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7412795393807183872](https://www.linkedin.com/feed/update/urn:li:share:7412795393807183872)

#### GPTCelltype
R software package for GPT-4’s automated cell type annotation.
- Paper: [https://www.nature.com/articles/s41592-024-02235-4](https://www.nature.com/articles/s41592-024-02235-4)
- Code: [https://github.com/Winnie09/GPTCelltype](https://github.com/Winnie09/GPTCelltype)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7181624152015945730/](https://www.linkedin.com/feed/update/urn:li:share:7181624152015945730/)

#### M3A
M3A is a standardized framework to evaluate LLM-based agentic AI for multi-step, multimodal biological discovery.
- Paper: [https://doi.org/10.64898/2026.06.04.729919](https://doi.org/10.64898/2026.06.04.729919)
- Code: [https://github.com/vanallenlab/agentic-ai-codebase](https://github.com/vanallenlab/agentic-ai-codebase)
- Code: [https://github.com/vanallenlab/agentic-ai-analysis](https://github.com/vanallenlab/agentic-ai-analysis)
- Website: [https://drive.google.com/drive/folders/1V6rzANmdUg4miOtu5umKhpHC5rXW0LNM?usp=sharing](https://drive.google.com/drive/folders/1V6rzANmdUg4miOtu5umKhpHC5rXW0LNM?usp=sharing)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7489218704564523008](https://www.linkedin.com/feed/update/urn:li:ugcPost:7489218704564523008)

#### MarkerGeneBERT
Exciting news for the bioinformatics community! A recent study published in bioRxiv and featured by CBIRT unveils MarkerGeneBERT, a cutting-edge NLP system transforming the way we extract cell type markers from single-cell sequencing literature.
- Paper: [https://www.nature.com/articles/s41598-024-72204-6](https://www.nature.com/articles/s41598-024-72204-6)
- Code: [https://github.com/chengpeng1116/MarkerGeneBERT](https://github.com/chengpeng1116/MarkerGeneBERT)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7169226461638180864/](https://www.linkedin.com/feed/update/urn:li:share:7169226461638180864/)

#### mLLMCelltype
mLLMCelltype is an iterative multi-LLM consensus framework for annotating scRNA-seq cell types using marker genes and tissue context.
- Paper: [https://doi.org/10.1101/2025.04.10.647852](https://doi.org/10.1101/2025.04.10.647852)
- Code: [https://github.com/cafferychen777/mLLMCelltype](https://github.com/cafferychen777/mLLMCelltype)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7486407700617093120](https://www.linkedin.com/feed/update/urn:li:ugcPost:7486407700617093120)

#### OmniCellAgent
Multi-agent AI framework (planner/executor/reporter) for omics-driven scientific discovery
- Paper: [https://www.biorxiv.org/content/10.1101/2025.07.31.667797v3](https://www.biorxiv.org/content/10.1101/2025.07.31.667797v3)
- Code: [https://github.com/FuhaiLiAiLab/OmniCellAgent](https://github.com/FuhaiLiAiLab/OmniCellAgent)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7470480486109319168](https://www.linkedin.com/feed/update/urn:li:ugcPost:7470480486109319168)

#### PantheonOS
Multi-agent framework that orchestrates single-cell and spatial genomics analyses through domain-specific agents and adapts analysis code and workflows.
- Paper: [https://www.biorxiv.org/content/10.64898/2026.02.26.707870v1](https://www.biorxiv.org/content/10.64898/2026.02.26.707870v1)
- Code: [https://github.com/aristoteleo/pantheon-agents](https://github.com/aristoteleo/pantheon-agents)
- Code: [https://github.com/aristoteleo/pantheonos-reproducibility](https://github.com/aristoteleo/pantheonos-reproducibility)
- Website: [https://pantheonos.stanford.edu](https://pantheonos.stanford.edu)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7516505958748049409](https://www.linkedin.com/feed/update/urn:li:ugcPost:7516505958748049409)

#### Paper2Agent
Paper2Agent is a multi-agent system that converts research papers and their codebases into queryable AI paper agents.
- Paper: [https://doi.org/10.1038/s41586-026-11044-y](https://doi.org/10.1038/s41586-026-11044-y)
- Code: [https://github.com/jmiao24/Paper2Agent](https://github.com/jmiao24/Paper2Agent)
- Website: [https://huggingface.co/spaces/Paper2Agent/alphagenome_agent](https://huggingface.co/spaces/Paper2Agent/alphagenome_agent)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7510048961575944192](https://www.linkedin.com/feed/update/urn:li:share:7510048961575944192)

#### rbio1
Suite of 3B-parameter reasoning models trained with predictions from Virtual Cell Models (VCMs) as soft biological verifiers for scientific reasoning.
- Paper: [https://www.biorxiv.org/content/10.1101/2025.08.18.670981v4](https://www.biorxiv.org/content/10.1101/2025.08.18.670981v4)
- Code: [https://github.com/czi-ai/rbio](https://github.com/czi-ai/rbio)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7447650054665981953](https://www.linkedin.com/feed/update/urn:li:share:7447650054665981953)

#### scChat
LLM-powered multi-agent co-pilot for contextualized, interactive scRNA-seq analysis.
- Paper: [https://aiche.onlinelibrary.wiley.com/doi/10.1002/aic.70285](https://aiche.onlinelibrary.wiley.com/doi/10.1002/aic.70285)
- Code: [https://github.com/li-group/scChat](https://github.com/li-group/scChat)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7432446120775036928](https://www.linkedin.com/feed/update/urn:li:ugcPost:7432446120775036928)

---

#### SpatialClaw
SpatialClaw is an end-to-end LLM-agent autonomous ecosystem for unified spatial and multi-omics analysis via a conversational interface.
- Paper: [https://doi.org/10.64898/2026.05.21.723451](https://doi.org/10.64898/2026.05.21.723451)
- Code: [https://github.com/ShangBioLab/SpatialClaw](https://github.com/ShangBioLab/SpatialClaw)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7484990853938290688](https://www.linkedin.com/feed/update/urn:li:ugcPost:7484990853938290688)

## Infrastructure, Resources & Applications

### Data Infrastructure & Scalable Computing

#### AMP-AD multi-ethnic snRNA/snATAC atlas
AMP-AD multi-ethnic snRNA/snATAC atlas is a multi-region single-nucleus multi-omics resource linking cell-type programs to Alzheimer’s pathology.
- Paper: [https://doi.org/10.1038/s41586-026-10793-0](https://doi.org/10.1038/s41586-026-10793-0)
- Website: [https://vmenon.shinyapps.io/ampad2_snrnaseq](https://vmenon.shinyapps.io/ampad2_snrnaseq)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7504975533542383618](https://www.linkedin.com/feed/update/urn:li:ugcPost:7504975533542383618)

#### annbatch
Zarr-native mini-batch data loader for out-of-core deep learning on anndata.
- Paper: [https://arxiv.org/abs/2604.01949](https://arxiv.org/abs/2604.01949)
- Code: [https://github.com/scverse/annbatch](https://github.com/scverse/annbatch)
- Website: [https://annbatch.readthedocs.io/en/stable/](https://annbatch.readthedocs.io/en/stable/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7459314659318300672](https://www.linkedin.com/feed/update/urn:li:share:7459314659318300672)

#### anndataR
R package that natively reads and writes H5AD and enables conversion between AnnData, SingleCellExperiment, and Seurat.
- Paper: [https://doi.org/10.1101/2025.08.18.669052](https://doi.org/10.1101/2025.08.18.669052)
- Code: [https://github.com/scverse/anndataR](https://github.com/scverse/anndataR)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7438245347144962048](https://www.linkedin.com/feed/update/urn:li:ugcPost:7438245347144962048)

#### BPCells
R package that focus on performance and speed for scRNAseq
- Paper: [https://www.biorxiv.org/content/10.1101/2025.03.27.645853v1](https://www.biorxiv.org/content/10.1101/2025.03.27.645853v1)
- Code: [https://bnprks.github.io/BPCells/index.html](https://bnprks.github.io/BPCells/index.html)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7129362458183352320/](https://www.linkedin.com/feed/update/urn:li:share:7129362458183352320/)

#### Cellfm-datasets
Cellfm-datasets is a unified CSR-memmap data infrastructure exposing single-cell and spatial transcriptomics via Hugging Face and PyTorch interfaces.
- Paper: [https://doi.org/10.64898/2026.06.11.731508](https://doi.org/10.64898/2026.06.11.731508)
- Code: [https://github.com/PangJiangShuan/cellfm-datasets](https://github.com/PangJiangShuan/cellfm-datasets)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7487866297771397120](https://www.linkedin.com/feed/update/urn:li:ugcPost:7487866297771397120)

#### cellNexus
Harmonised, quality-controlled resource for the Human Cell Atlas that aggregates 44M+ CELLxGENE/HCA cells through expression harmonisation, standardized QC (empty droplets, doublets, dead cells), and metadata enrichment via a four-layer pipeline.
- Paper: [https://doi.org/10.64898/2026.04.14.718336](https://doi.org/10.64898/2026.04.14.718336)
- Code: [https://github.com/MangiolaLaboratory/cellNexus](https://github.com/MangiolaLaboratory/cellNexus)
- Code: [https://pypi.org/project/cellnexuspy/0.1.0/](https://pypi.org/project/cellnexuspy/0.1.0/)
- Website: [https://www.cellnexus.org](https://www.cellnexus.org)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7473381807602896912](https://www.linkedin.com/feed/update/urn:li:ugcPost:7473381807602896912)

#### Cellsnake
Comprehensive, reproducible, and accessible single-cell data analysis workflow in Snakemake.
- Paper: [https://academic.oup.com/gigascience/article/doi/10.1093/gigascience/giad091/7330891?login=false](https://academic.oup.com/gigascience/article/doi/10.1093/gigascience/giad091/7330891?login=false)
- Code: [https://github.com/sinanugur/cellsnake](https://github.com/sinanugur/cellsnake)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7128653871987515393/](https://www.linkedin.com/feed/update/urn:li:share:7128653871987515393/)

#### CyteArc
Cloud-native framework for in-place analysis of large single-cell atlases using dual-orientation Zarr storage and provenance-linked immutable artifacts.
- Paper: [https://doi.org/10.64898/2026.11.24.768888](https://doi.org/10.64898/2026.11.24.768888)
- Code: [https://github.com/NygenAnalytics/CyteArc](https://github.com/NygenAnalytics/CyteArc)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7538986900301463552](https://www.linkedin.com/feed/update/urn:li:share:7538986900301463552)

#### h5adify
Search, download, and convert public single-cell / spatial datasets into standardized .h5ad (AnnData) with consistent metadata fields (.obs).
- Paper: [https://www.biorxiv.org/content/10.64898/2026.02.28.708740v1](https://www.biorxiv.org/content/10.64898/2026.02.28.708740v1)
- Code: [https://github.com/LOCImm/h5adify.git](https://github.com/LOCImm/h5adify.git)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7446094549526974466](https://www.linkedin.com/feed/update/urn:li:share:7446094549526974466)

#### minSCe
Standardized guidelines for reporting scRNA-seq experiments to improve reproducibility and data reuse.
- Paper: [https://pmc.ncbi.nlm.nih.gov/articles/PMC9302581/](https://pmc.ncbi.nlm.nih.gov/articles/PMC9302581/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7163064601088049153/](https://www.linkedin.com/feed/update/urn:li:share:7163064601088049153/)

#### NeMO Analytics
Cell-biologist‑friendly platform aggregating curated neocortical transcriptomic and multiomic datasets with interactive visualization and projection tools.
- Paper: [https://www.nature.com/articles/s41593-026-02204-4](https://www.nature.com/articles/s41593-026-02204-4)
- Code: [https://github.com/carlocolantuoni/NeocortexDevelopment_Sonthalia2024/](https://github.com/carlocolantuoni/NeocortexDevelopment_Sonthalia2024/)
- Website: [https://nemoanalytics.org/landing/neocortex](https://nemoanalytics.org/landing/neocortex)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7453704697481424896](https://www.linkedin.com/feed/update/urn:li:ugcPost:7453704697481424896)

#### Neuroblastoma Cell Atlas
Neuroblastoma Cell Atlas is a single-cell atlas and tumor surface antigen panel for metastatic bone marrow neuroblastoma.
- Paper: [https://www.mdpi.com/2073-4409/15/13/1139](https://www.mdpi.com/2073-4409/15/13/1139)
- Website: [http://neuroblastomacellatlas.org](http://neuroblastomacellatlas.org)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7503086594266955776](https://www.linkedin.com/feed/update/urn:li:share:7503086594266955776)

#### PANGEA
PANGEA is a single-cell and spatial reference atlas and toolkit for comparing cell types and multicellular disease responses across organs and conditions.
- Paper: [https://doi.org/10.1038/s41592-026-03295-4](https://doi.org/10.1038/s41592-026-03295-4)
- Code: [https://github.com/srkim727/pangeapy](https://github.com/srkim727/pangeapy)
- Website: [https://pangeapy.org/](https://pangeapy.org/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7534909774702891009](https://www.linkedin.com/feed/update/urn:li:ugcPost:7534909774702891009)

#### pannda
pannda is an interactive atlas for exploring cell-type-resolved proteomic changes in Alzheimer’s disease models alongside single-cell RNA-seq findings.
- Paper: [https://www.cell.com/neuron/fulltext/S0896-6273(26)00815-9](https://www.cell.com/neuron/fulltext/S0896-6273(26)00815-9)
- Website: [https://penglab.shinyapps.io/pannda](https://penglab.shinyapps.io/pannda)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7535431208407601152](https://www.linkedin.com/feed/update/urn:li:share:7535431208407601152)

#### rapids-singlecell
GPU-accelerated framework for scalable single-cell analysis operating directly on AnnData.
- Code: [https://github.com/scverse/rapids-singlecell](https://github.com/scverse/rapids-singlecell)
- Website: [https://rapids-singlecell.readthedocs.io/en/stable](https://rapids-singlecell.readthedocs.io/en/stable)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7445835348217184256](https://www.linkedin.com/feed/update/urn:li:share:7445835348217184256)

#### SCAHN
SCAHN is an integrated atlas of human neutrophil single-cell states across tissues and diseases that provides state signatures for identifying neutrophil populations and relating them to clinical outcomes.
- Paper: [https://doi.org/10.1038/s41590-026-02671-8](https://doi.org/10.1038/s41590-026-02671-8)
- Code: [https://github.com/Khatri-Lab/SCAHN](https://github.com/Khatri-Lab/SCAHN)
- Website: [https://scahn.khatrilab.org/](https://scahn.khatrilab.org/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7524473520425369602](https://www.linkedin.com/feed/update/urn:li:ugcPost:7524473520425369602)

#### ScaleSC
Fast and scalable single-cell RNA-seq data analysis pipeline powered by GPU.
- Paper: [https://academic.oup.com/bioinformaticsadvances/article/5/1/vbaf167/8205667?login=false](https://academic.oup.com/bioinformaticsadvances/article/5/1/vbaf167/8205667?login=false)
- Code: [https://github.com/interactivereport/ScaleSC](https://github.com/interactivereport/ScaleSC)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7364715839620632576](https://www.linkedin.com/feed/update/urn:li:share:7364715839620632576)

#### scFAIR
scFAIR is a consortium of resources providing added-value curation and metadata standards to improve FAIR compliance and reduce fragmentation of single-cell RNA-Seq data.
- Paper: [https://doi.org/10.64898/2026.06.05.730084](https://doi.org/10.64898/2026.06.05.730084)
- Website: [https://www.sc-fair.org/metadata-schema](https://www.sc-fair.org/metadata-schema)
- Website: [https://www.sc-fair.org/](https://www.sc-fair.org/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7487218526395682816](https://www.linkedin.com/feed/update/urn:li:ugcPost:7487218526395682816)

#### scFlowReport
Configuration-driven workflow that combines differential expression, regulon, cell-cell communication, and enrichment analyses of annotated scRNA-seq data into a reproducible report.
- Paper: [https://www.mdpi.com/2218-273X/16/9/1288](https://www.mdpi.com/2218-273X/16/9/1288)
- Code: [https://github.com/ibclab-hub/scFlowReport](https://github.com/ibclab-hub/scFlowReport)
- Website: [https://ibclab-hub.github.io/scFlowReport/example/Skin/](https://ibclab-hub.github.io/scFlowReport/example/Skin/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7527821089696071680](https://www.linkedin.com/feed/update/urn:li:share:7527821089696071680)

#### scPortrait
Scverse package and file format for large-scale single-cell imaging and multimodal analysis.
- Paper: [https://www.biorxiv.org/content/10.1101/2025.09.22.677590v1](https://www.biorxiv.org/content/10.1101/2025.09.22.677590v1)
- Code: [https://github.com/MannLabs/scPortrait](https://github.com/MannLabs/scPortrait)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7378838610277552128](https://www.linkedin.com/feed/update/urn:li:share:7378838610277552128)

#### scTab
Single-cell corpus and benchmarking resource for testing how pretraining dataset size and diversity affect foundation-model performance.
- Paper: [https://www.nature.com/articles/s41592-026-03120-y](https://www.nature.com/articles/s41592-026-03120-y)
- Code: [https://github.com/microsoft/scFM-dataselection](https://github.com/microsoft/scFM-dataselection)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7526668045889748993](https://www.linkedin.com/feed/update/urn:li:ugcPost:7526668045889748993)

#### SingleRust
Toolkit designed to overcome scalability limits in single-cell RNA-seq analysis.
- Paper: [https://www.biorxiv.org/content/10.1101/2025.08.04.668429v2](https://www.biorxiv.org/content/10.1101/2025.08.04.668429v2)
- Code: [https://github.com/SingleRust](https://github.com/SingleRust)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7365780434359660547](https://www.linkedin.com/feed/update/urn:li:share:7365780434359660547)

#### SpaceBlocks
Snakemake workflow that standardizes platform-specific spatial transcriptomics data in AnnData and coordinates expert-supervised QC, annotation, and cohort-level downstream analysis.
- Paper: [http://biorxiv.org/content/10.64898/2026.10.30.763100v1](http://biorxiv.org/content/10.64898/2026.10.30.763100v1)
- Code: [https://github.com/cbib/SpaceBlocks](https://github.com/cbib/SpaceBlocks)
- Website: [https://snakemake.github.io/snakemake-workflow-catalog/docs/workflows/cbib/SpaceBlocks.html](https://snakemake.github.io/snakemake-workflow-catalog/docs/workflows/cbib/SpaceBlocks.html)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7529821251586990080](https://www.linkedin.com/feed/update/urn:li:share:7529821251586990080)

#### SpatialData
Recently published in Nature Methods by Josh Moore, Fabian J. Theis, Oliver Stegle & others.
- Paper: [https://www.nature.com/articles/s41592-024-02212-x](https://www.nature.com/articles/s41592-024-02212-x)
- Code: [https://spatialdata.scverse.org/en/latest/](https://spatialdata.scverse.org/en/latest/)
- LinkedIn posts:
  - [https://www.linkedin.com/feed/update/urn:li:share:7200155009638928384/](https://www.linkedin.com/feed/update/urn:li:share:7200155009638928384/)
  - [https://www.linkedin.com/feed/update/urn:li:share:7163881242071969794/](https://www.linkedin.com/feed/update/urn:li:share:7163881242071969794/)

#### Tahoe-100M
A single-cell drug-perturbation atlas profiling approximately 100 million transcriptomes to map drug-induced phenotypes across cancer cell lines.
- Paper: [https://doi.org/10.1016/j.cell.2026.08.035](https://doi.org/10.1016/j.cell.2026.08.035)
- Code: [https://github.com/ArcInstitute/arc-virtual-cell-atlas](https://github.com/ArcInstitute/arc-virtual-cell-atlas)
- Website: [https://doi.org/10.5281/zenodo.21864540](https://doi.org/10.5281/zenodo.21864540)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:ugcPost:7517968152580767745](https://www.linkedin.com/feed/update/urn:li:ugcPost:7517968152580767745)

#### Thyra
Python library that converts mass spectrometry imaging data into OME-NGFF/SpatialData for multimodal spatial-omics analysis with harmonized mass axes and sparse storage.
- Paper: [https://doi.org/10.64898/2026.01.26.700792](https://doi.org/10.64898/2026.01.26.700792)
- Code: [https://github.com/M4i-Imaging-Mass-Spectrometry/thyra](https://github.com/M4i-Imaging-Mass-Spectrometry/thyra)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7527284528537788416](https://www.linkedin.com/feed/update/urn:li:share:7527284528537788416)

#### Tidyomics
Merges the tidy data principles of R's tidyverse with the powerful omic data analysis capabilities of Bioconductor, designed to enhance the efficiency and effectiveness of your research.
- Paper: [https://www.biorxiv.org/content/10.1101/2023.09.10.557072v3](https://www.biorxiv.org/content/10.1101/2023.09.10.557072v3)
- Code: [https://github.com/tidyomics/tidyomics](https://github.com/tidyomics/tidyomics)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7189537797257498624/](https://www.linkedin.com/feed/update/urn:li:share:7189537797257498624/)

### Disease Genes, Drug Response & Discovery

#### CellAwareGNN
Single-cell-enhanced knowledge graph foundation model for drug indication prediction.
- Paper: [https://doi.org/10.64898/2026.02.20.707076](https://doi.org/10.64898/2026.02.20.707076)
- Code: [https://github.com/OHPENLab/CellAwareGNN](https://github.com/OHPENLab/CellAwareGNN)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7439040317821030400](https://www.linkedin.com/feed/update/urn:li:share:7439040317821030400)

#### DREEP
Predicts drug sensitivity at the single-cell level from transcriptomic data, leveraging pharmacogenomic screens, o prioritize drugs based on single-cell transcriptional profiles
- Paper: [https://link.springer.com/article/10.1186/s12916-023-03182-1](https://link.springer.com/article/10.1186/s12916-023-03182-1)
- Code: [https://github.com/gambalab/DREEP](https://github.com/gambalab/DREEP)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7145307466166177792/](https://www.linkedin.com/feed/update/urn:li:share:7145307466166177792/)

#### SDMap
Database of spatial drug perturbation maps.
- Paper: [https://doi.org/10.1093/nar/gkaf1046](https://doi.org/10.1093/nar/gkaf1046)
- Website: [http://bio-bigdata.hrbmu.edu.cn/SDMap/](http://bio-bigdata.hrbmu.edu.cn/SDMap/)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7393575487907971072](https://www.linkedin.com/feed/update/urn:li:share:7393575487907971072)

#### STIGMA
STIGMA predicts the disease-causing probability of genes based on their expression profiles across cell types, while considering the temporal dynamics during the embryogenesis of a healthy (wild-type) organism.
- Paper: [https://www.sciencedirect.com/science/article/pii/S0002929723004433](https://www.sciencedirect.com/science/article/pii/S0002929723004433)
- Code: [https://github.com/SpielmannLab/STIGMA](https://github.com/SpielmannLab/STIGMA)
- LinkedIn post: [https://www.linkedin.com/feed/update/urn:li:share:7167842089987248129/](https://www.linkedin.com/feed/update/urn:li:share:7167842089987248129/)
