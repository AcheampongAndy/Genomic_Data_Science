# Genomic Data Science

**Johns Hopkins University | Coursera Specialization**

**Learning progress:** 3 of 6 courses completed (50%) — updated December 8, 2026.

![Python](https://img.shields.io/badge/Python-3776AB?logo=python&logoColor=white)
![R](https://img.shields.io/badge/R-276DC3?logo=r&logoColor=white)
![Bioconductor](https://img.shields.io/badge/Bioconductor-008C76)
![Linux](https://img.shields.io/badge/Linux-FCC624?logo=linux&logoColor=black)
![Field](https://img.shields.io/badge/Field-Bioinformatics-555555)

## Table of Contents

- [About the specialization](#about-the-specialization)
- [Learning objectives](#learning-objectives)
- [Course curriculum](#course-curriculum)
- [Instructors](#instructors)
- [Tools and technologies](#tools-and-technologies)
- [Repository structure](#repository-structure)
- [Learning progress](#learning-progress)
- [Research applications](#research-applications)
- [Reproducibility](#reproducibility)
- [Academic integrity and attribution](#academic-integrity-and-attribution)
- [Resources](#resources)

## About the Specialization

Genomic data science brings together molecular biology, genetics, computational science and statistics to investigate biological information encoded in genomes. Modern sequencing experiments generate large volumes of data that must be processed, analysed and interpreted before meaningful biological conclusions can be drawn.

The [Genomic Data Science Specialization](https://www.coursera.org/specializations/genomic-data-science), developed by Johns Hopkins University and offered through Coursera, introduces the biological principles and computational techniques required to work with sequencing data. Its curriculum progresses from understanding how genomic measurements are generated to implementing sequence-analysis algorithms, operating bioinformatics software and applying statistical methods to genomic experiments.

This repository is a personal learning portfolio for the specialization. It is intended to document independently written study notes, original code, supplementary exercises, reproducible analyses and independent projects. It is not an official Johns Hopkins University or Coursera repository.

The official specialization listing, reviewed on 29 November 2026, contains six courses. The descriptions below summarise their published syllabi in original wording; the proposed portfolio projects and broader research applications are personal learning goals rather than official course requirements.

## Learning Objectives

Through this specialization, I aim to develop the ability to:

- Explain the relationships between DNA, RNA, proteins, genes and observable biological characteristics.
- Understand how sequencing experiments produce genomic measurements and how those measurements can be used to investigate biological questions.
- Write Python programs to read, manipulate and analyse biological sequences.
- Implement computational approaches for sequence matching, alignment and genome assembly.
- Use a Unix/Linux environment to manage genomic files and execute bioinformatics workflows.
- Work with genomic annotations, sequence data and gene expression measurements in R and Bioconductor.
- Apply experimental design, exploratory analysis, regression, normalization and statistical testing to genomic studies.
- Interpret high-dimensional genomic data while accounting for technical variation, confounding and multiple comparisons.
- Document computational analyses so that their methods and results can be reproduced.

## Course Curriculum

| No. | Course | Instructor(s) | Principal focus |
|:---:|---|---|---|
| 1 | [Introduction to Genomic Technologies](https://www.coursera.org/learn/introduction-genomics) | Steven Salzberg; Jeff Leek | Molecular biology and sequencing |
| 2 | [Python for Genomic Data Science](https://www.coursera.org/learn/python-genomics) | Mihaela Pertea; Steven Salzberg | Programming for genomics |
| 3 | [Algorithms for DNA Sequencing](https://www.coursera.org/learn/dna-sequencing) | Ben Langmead; Jacob Pritt | Sequence analysis and assembly |
| 4 | [Command Line Tools for Genomic Data Science](https://www.coursera.org/learn/genomic-tools) | Liliana Florea | Unix and bioinformatics workflows |
| 5 | [Bioconductor for Genomic Data Science](https://www.coursera.org/learn/bioconductor) | Kasper Daniel Hansen | Genomic analysis in R |
| 6 | [Statistics for Genomic Data Science](https://www.coursera.org/learn/statistical-genomics) | Jeff Leek | Statistical inference for genomics |

### 1. Introduction to Genomic Technologies

**Instructors:** Steven Salzberg, PhD; Jeff Leek, PhD  
**Official course:** [Coursera](https://www.coursera.org/learn/introduction-genomics)

This course establishes the biological and quantitative background needed to understand genome-scale experiments. It explains how genetic information is stored and expressed, how laboratory technologies measure it, and how computational analysis turns measurements into evidence.

| Module | Main topics |
|---|---|
| 1 | Molecular and cell biology, genome organization, transcription, translation and genotype–phenotype relationships |
| 2 | PCR, next-generation sequencing and applications of genomic measurements |
| 3 | Computing fundamentals, algorithms and the role of software in genomic analysis |
| 4 | Reproducible research, experimental design, variation, statistical inference, correlation and causation |

**Expected outcome:** Be able to describe the origin of genomic data, distinguish biological and computational questions, and explain why careful experimental design and analysis are necessary.

### 2. Python for Genomic Data Science

**Instructors:** Mihaela Pertea, PhD; Steven Salzberg, PhD  
**Official course:** [Coursera](https://www.coursera.org/learn/python-genomics)

This course develops programming skills through the Python language and interactive notebooks, preparing learners to automate repetitive tasks and manipulate biological information programmatically.

| Module | Main topics |
|---|---|
| 1 | Python syntax, variables, expressions and introductory programming |
| 2 | Data structures, conditional statements and iteration |
| 3 | Functions, modules and reusable packages |
| 4 | File input and output, interaction with external resources and Biopython |

**Expected outcome:** Write structured Python scripts and notebooks capable of processing sequence information, reading files and automating basic genomic calculations.

**Completed:** December 3, 2026 | [View course certificate](https://coursera.org/verify/0WJS681UUCKP)

**Course work:** [Study notes, practice scripts and final project overview](python-for-genomic-data-science/README.md).

**Completed course project — DNA Sequence Analysis:** I developed a modular Python command-line workflow for multi-FASTA parsing, record counting, sequence length statistics, open reading frame searches across six reading frames, and overlapping DNA repeat frequency analysis. The project uses separate functions for each task and an interactive main script to summarise the results. The public course README documents the implementation and its limitations without publishing assessment questions, answers or restricted files.

### 3. Algorithms for DNA Sequencing

**Instructors:** Ben Langmead, PhD; Jacob Pritt  
**Official course:** [Coursera](https://www.coursera.org/learn/dna-sequencing)

Sequencing instruments often generate fragments rather than an entire continuous genome. This course investigates the computational problems involved in locating, comparing and reconstructing DNA sequences. Python is used to implement algorithms and examine sequencing data.

| Module | Main topics |
|---|---|
| 1 | DNA as strings, sequencing reads, FASTQ, quality scores and exact matching |
| 2 | Pattern-search preprocessing, Boyer–Moore, indexing and inexact matching |
| 3 | Edit distance, dynamic programming, sequence alignment and read overlaps |
| 4 | Genome assembly algorithms and graph-based representations |

**Expected outcome:** Understand why sequence analysis is computationally challenging and implement foundational algorithms for matching, aligning and assembling DNA reads.

**Completed:** December 8, 2026 | [View course certificate](https://www.coursera.org/account/accomplishments/verify/9MKQTKFBR93N)

**Course work:** [Study notes, 32 independent Python practice scripts and coursework overview](algorithms-for-dna-sequencing/README.md).

**Completed coursework — DNA Sequence Analysis and Genome Assembly:** Through four programming assignments, I practised exact and approximate sequence matching, compared search algorithms, used k-mer and spaced-seed indexes, implemented dynamic programming for edit distance, constructed overlap graphs and explored genome assembly. The public course folder contains supplementary examples with synthetic inputs; graded solutions, official datasets and assessment results are excluded.

### 4. Command Line Tools for Genomic Data Science

**Instructor:** Liliana Florea, PhD  
**Official course:** [Coursera](https://www.coursera.org/learn/genomic-tools)

This course teaches the use of shell commands and specialist genomic software for processing large biological datasets. It connects file management and text processing with practical sequencing-analysis workflows.

| Module | Main topics |
|---|---|
| 1 | Unix navigation, file operations, redirection, querying and archiving |
| 2 | Genomic file representations and utilities for manipulating genomic information |
| 3 | Read mapping, sequence variation, variant calling, Bowtie, BWA, SAMtools and BCFtools |
| 4 | Transcriptome analysis, RNA-seq workflows and visual inspection using IGV |

**Expected outcome:** Use the terminal to handle genomic files, chain commands into workflows, run alignment and variant-analysis tools, and inspect genomic results.

**Software note:** The original syllabus includes older RNA-seq tools such as TopHat and Cufflinks. Historical course workflows will be identified as such; independent projects may use maintained alternatives where appropriate.

### 5. Bioconductor for Genomic Data Science

**Instructor:** Kasper Daniel Hansen, PhD  
**Official course:** [Coursera](https://www.coursera.org/learn/bioconductor)

Bioconductor is an ecosystem of R packages for computational biology. This course teaches learners to represent genomic data in standard objects, access annotations and use specialised packages to process different molecular measurements.

| Module | Main topics |
|---|---|
| 1 | R and Bioconductor setup, genomic intervals, IRanges, GRanges and AnnotationHub |
| 2 | Sequence representation with Biostrings and BSgenome, genomic features and data import |
| 3 | ExpressionSet, SummarizedExperiment, GEOquery, biomaRt and R's S4 object system |
| 4 | Short-read data, Rsamtools, limma, oligo, minfi and count-based RNA-seq analysis |

**Expected outcome:** Work with standard Bioconductor data containers, retrieve annotations, manipulate genomic intervals and establish R-based genomic analysis workflows.

### 6. Statistics for Genomic Data Science

**Instructor:** Jeff Leek, PhD  
**Official course:** [Coursera](https://www.coursera.org/learn/statistical-genomics)

Genomic measurements are affected by biological variation, experimental conditions and technical noise. This course introduces statistical approaches for separating meaningful biological patterns from variation and evaluating the strength of evidence in genomic studies.

| Module | Main topics |
|---|---|
| 1 | Reproducibility, R Markdown, experimental design, exploratory analysis, transformations and clustering |
| 2 | Preprocessing, normalization, linear models and batch effects |
| 3 | Logistic and count regression, generalized linear models, permutation tests, p-values and multiple testing |
| 4 | Gene set enrichment and workflows for RNA-seq, ChIP-seq, DNA methylation, GWAS and eQTL studies |

**Expected outcome:** Select appropriate statistical methods for genomic data, assess uncertainty, account for confounding and multiplicity, and communicate results through reproducible analyses.

## Instructors

The seven instructors listed across the official course pages are acknowledged below. Their contributions are described in relation to the specialization, rather than as claims about their current institutional appointments.

| Instructor | Teaching contribution |
|---|---|
| Steven Salzberg, PhD | Genomics foundations and computational programming |
| Jeff Leek, PhD | Genomic data science foundations, statistical analysis and reproducible research |
| Mihaela Pertea, PhD | Python programming for biological data |
| Ben Langmead, PhD | Computational methods for sequence matching, alignment and assembly |
| Jacob Pritt | DNA sequencing algorithms and their implementation |
| Liliana Florea, PhD | Command-line bioinformatics and sequencing workflows |
| Kasper Daniel Hansen, PhD | R, Bioconductor and genomic data representation |

## Tools and Technologies

| Tool or technology | Application |
|---|---|
| Python and Biopython | Biological sequence processing and computational algorithms |
| Jupyter / IPython | Interactive computational notebooks |
| R and R Markdown | Statistical analysis, visualization and reproducible reporting |
| Bioconductor | Genomic data structures, annotations and omics analysis |
| Unix/Linux and shell scripting | File processing and workflow automation |
| Bowtie, BWA, SAMtools and BCFtools | Read alignment, alignment processing and variant analysis |
| Integrated Genomics Viewer (IGV) | Interactive exploration of genomic tracks |
| Git and GitHub | Version control and portfolio documentation (repository tools) |

Common genomic formats relevant to these workflows include FASTA (sequences), FASTQ (reads and quality scores), SAM/BAM (alignments), VCF (variants), and BED/GFF/GTF (genomic features and intervals).

## Repository Structure

The first three course directories reflect completed course work; the remaining directories are planned and will be added as learning progresses.

```text
Genomic_Data_Science/
├── README.md
├── .gitignore
├── introduction-to-genomic-technologies/
├── python-for-genomic-data-science/
│   └── README.md
├── algorithms-for-dna-sequencing/
│   └── README.md
├── 04-command-line-tools-for-genomic-data-science/
├── 05-bioconductor-for-genomic-data-science/
├── 06-statistics-for-genomic-data-science/
├── projects/
└── resources/
```

Individual course directories may contain independently written notes, scripts, notebooks and permitted supporting materials. The `projects/` directory will contain original analyses and extensions beyond the assessed coursework, and `resources/` will hold useful links and references.

## Learning Progress

**Completed:** 3 of 6 courses (50%). The remaining three courses are not yet marked as completed.

Last updated: December 8, 2026.

- [x] Introduction to Genomic Technologies
  - Completed: November 24, 2026
  - [Verified Certificate](https://coursera.org/verify/0GDIWCTJ2LOI)
- [x] [Python for Genomic Data Science](python-for-genomic-data-science/README.md)
  - Completed: December 3, 2026
  - [View course certificate](https://coursera.org/verify/0WJS681UUCKP)
  - [Final project overview](python-for-genomic-data-science/README.md#9-final-project-dna-sequence-analysis)
- [x] [Algorithms for DNA Sequencing](algorithms-for-dna-sequencing/README.md)
  - Completed: December 8, 2026
  - [View course certificate](https://www.coursera.org/account/accomplishments/verify/9MKQTKFBR93N)
  - [Coursework overview](algorithms-for-dna-sequencing/README.md#completed-coursework-overview)
- [ ] Command Line Tools for Genomic Data Science
- [ ] Bioconductor for Genomic Data Science
- [ ] Statistics for Genomic Data Science

## Research Applications

The knowledge acquired through this specialization provides a foundation for further study in computational biology, cancer genomics, transcriptomics, statistical genetics and biomedical data science. Potential independent projects include:

- Developing a Python notebook to describe nucleotide composition and compare biological sequences.
- Comparing sequence-matching algorithms using synthetic or openly licensed datasets.
- Constructing a small, documented command-line workflow for public sequencing data.
- Investigating gene expression differences in an openly accessible dataset using R and Bioconductor.
- Exploring the role of multiple-testing correction in high-dimensional biological analyses.

These are proposed portfolio projects, not completed work or official Coursera assignments. More advanced areas, such as single-cell and spatial transcriptomics, require additional training beyond this specialization.

## Reproducibility

As analyses are added, the goal is to provide dataset provenance, software versions, installation instructions, analysis scripts, relevant parameters and clear explanations of results. Large or restricted genomic datasets should not be committed to Git. Where permitted, data access instructions and accession identifiers will be provided instead. Personally identifiable information, credentials and controlled-access data must not be published.

## Academic Integrity and Attribution

All original course materials remain the property of their respective rights holders. The specialization is credited to Johns Hopkins University and its instructors, with Coursera as the learning platform.

This public portfolio is intended for original study summaries, independently developed examples and shareable research exercises. It will not distribute restricted lecture materials, quiz answers, graded assignment solutions or assessment content without explicit permission. AI assistance was used to prepare supplementary practice examples and documentation; these are not presented as independently authored graded submissions. Any third-party code or dataset used will be credited and handled under its applicable license or data-use terms.

See [Coursera's Terms of Use and Honor Code](https://www.coursera.org/about/terms).

## Resources

### Official specialization and course pages

- [Genomic Data Science Specialization — Johns Hopkins University](https://www.coursera.org/specializations/genomic-data-science)
- Individual course syllabi are linked in the curriculum and each course section above.

### Supplementary technical and data resources

- [Python documentation](https://docs.python.org/3/)
- [Biopython](https://biopython.org/)
- [R Project](https://www.r-project.org/)
- [Bioconductor](https://bioconductor.org/)
- [SAMtools and BCFtools](https://www.htslib.org/)
- [NCBI Gene Expression Omnibus (GEO)](https://www.ncbi.nlm.nih.gov/geo/)
- [NCBI Sequence Read Archive (SRA)](https://www.ncbi.nlm.nih.gov/sra)
- [Ensembl](https://www.ensembl.org/)
- [GitHub documentation](https://docs.github.com/)

---
