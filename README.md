# Genomic Data Science

**Academic tutorials and reproducible computational laboratories**

Molecular biology · Bioinformatics · Sequence algorithms · Transcriptomics · Statistical genomics

## Overview

Genomic data science integrates molecular biology, computational methods and statistical inference to investigate biological information encoded in genomes. Modern sequencing technologies generate extensive molecular measurements that require systematic processing, quality assessment and interpretation before reliable biological conclusions can be drawn.

This repository provides an academic teaching resource for students and researchers in genomics, bioinformatics, computational biology, applied mathematics and related quantitative disciplines. The material progresses from the biological foundations of genomic measurements to Python programming, sequence-analysis algorithms, command-line bioinformatics, R-based genomic analysis and statistical methodology.

The teaching approach connects conceptual foundations with mathematical reasoning, computational implementation and biological interpretation. The detailed programming and command-line tutorials use small illustrative examples and synthetic data to make computational procedures transparent and reproducible.

The curriculum is informed by the [Genomic Data Science Specialization](https://www.coursera.org/specializations/genomic-data-science) developed by Johns Hopkins University and offered through Coursera. This is an independent supplementary educational resource, not an official university or Coursera publication.

## Table of Contents

- [Learning objectives](#learning-objectives)
- [Educational resources](#educational-resources)
- [Teaching methodology](#teaching-methodology)
- [Course curriculum](#course-curriculum)
- [Tools and technologies](#tools-and-technologies)
- [Genomic analysis workflow](#genomic-analysis-workflow)
- [Repository structure](#repository-structure)
- [Laboratory setup](#laboratory-setup)
- [Research applications](#research-applications)
- [Reproducibility and methodological standards](#reproducibility-and-methodological-standards)
- [References and academic attribution](#references-and-academic-attribution)
- [Resources](#resources)

## Learning Objectives

The curriculum is designed to develop the following competencies:

- Explain the relationships between DNA, RNA, proteins, genes and observable biological characteristics.
- Understand how sequencing experiments produce genomic measurements and how those measurements can be used to investigate biological questions.
- Write Python programs to read, manipulate and analyse biological sequences.
- Implement computational approaches for sequence matching, alignment and genome assembly.
- Use a Unix/Linux environment to manage genomic files and execute bioinformatics workflows.
- Work with genomic annotations, sequence data and gene expression measurements in R and Bioconductor.
- Apply experimental design, exploratory analysis, regression, normalisation and statistical testing to genomic studies.
- Interpret high-dimensional genomic data while accounting for technical variation, confounding and multiple comparisons.
- Document computational analyses so that their methods and results can be reproduced.

## Educational Resources

The following detailed laboratory collections accompany the curriculum. Each collection includes a course-level guide, section-level documentation and executable examples.

| Tutorial collection | Computational laboratories | Principal methods |
|---|---:|---|
| [Python for Genomic Data Science](python-for-genomic-data-science/README.md) | 52 | Sequence processing, data structures, modular programming and Biopython |
| [Algorithms for DNA Sequencing](algorithms-for-dna-sequencing/README.md) | 32 | Exact and approximate matching, dynamic programming, alignment and assembly |
| [Command Line Tools for Genomic Data Science](command-line-tools-for-genomic-data-science/README.md) | 39 | Unix pipelines, genomic file formats, alignment, variant analysis and transcriptomics |
| **Total** | **123** | |

The curriculum below also outlines genomic technologies, Bioconductor and statistical genomics. The table counts the three detailed laboratory collections only; it does not imply that equivalent laboratory collections are available for every subject. Laboratory execution requirements and verification details are documented in the respective course guides.

## Teaching Methodology

The computational laboratories follow a structured approach:

1. **Objective:** Define the biological or computational question.
2. **Conceptual foundations:** Introduce the relevant scientific principles and mathematical definitions.
3. **Worked methodology:** Develop the reasoning behind an algorithm, statistical method or command-line procedure.
4. **Implementation:** Present the corresponding Python program or shell commands.
5. **Execution and example output:** Provide instructions for reproducing the example and interpreting its output.
6. **Interpretation and limitations:** Discuss assumptions, coordinate conventions, numerical results and biological relevance where applicable.
7. **Independent exercise:** Extend the method to a related problem and encourage independent verification.

Readers are encouraged to examine the input, predict the result, execute the implementation and explain any discrepancy before extending the method to larger datasets.

## Course Curriculum

The six subject areas below follow the source specialization's curriculum. Module descriptions summarise the course content; supplementary laboratories and research extensions are distinct from official assessments.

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
| 1 | Molecular and cell biology, genome organisation, transcription, translation and genotype–phenotype relationships |
| 2 | PCR, next-generation sequencing and applications of genomic measurements |
| 3 | Computing fundamentals, algorithms and the role of software in genomic analysis |
| 4 | Reproducible research, experimental design, variation, statistical inference, correlation and causation |

**Learning outcome:** Be able to describe the origin of genomic data, distinguish biological and computational questions, and explain why careful experimental design and analysis are necessary.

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

**Learning outcome:** Write structured Python scripts and notebooks capable of processing sequence information, reading files and automating basic genomic calculations.

**Computational laboratories:** [Python for Genomic Data Science](python-for-genomic-data-science/README.md) — 52 exercises covering fundamental programming, data structures, reusable functions, FASTA processing and Biopython.

**Integrative application:** A modular DNA sequence analysis workflow illustrates multi-FASTA parsing, record counting, sequence-length statistics, six-frame open reading frame (ORF) searches and overlapping substring frequency analysis. The technical overview addresses sequence orientation, coordinate conventions and the limitations of computational ORF prediction.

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

**Learning outcome:** Understand why sequence analysis is computationally challenging and implement foundational algorithms for matching, aligning and assembling DNA reads.

**Computational laboratories:** [Algorithms for DNA Sequencing](algorithms-for-dna-sequencing/README.md) — 32 exercises integrating mathematical derivations, Python implementations, worked examples and algorithm verification.

**Integrative application:** Exact and approximate matching, k-mer and spaced-seed indexing, edit distance, overlap graphs and genome reconstruction illustrate the relationship between algorithmic correctness, computational complexity and sequencing uncertainty.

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

**Learning outcome:** Use the terminal to handle genomic files, chain commands into workflows, run alignment and variant-analysis tools, and inspect genomic results.

**Software note:** The original syllabus includes older RNA-seq tools such as TopHat and Cufflinks. Historical workflows are distinguished from supplementary approaches using tools such as HISAT2, StringTie and count-based differential expression methods.

**Computational laboratories:** [Command Line Tools for Genomic Data Science](command-line-tools-for-genomic-data-science/README.md) — 39 exercises covering Unix pipelines, genomic formats, reference alignment, variant analysis and transcriptomics. Tool-dependent laboratories specify software prerequisites and distinguish demonstrated outputs from expected results.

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

**Learning outcome:** Work with standard Bioconductor data containers, retrieve annotations, manipulate genomic intervals and establish R-based genomic analysis workflows.

### 6. Statistics for Genomic Data Science

**Instructor:** Jeff Leek, PhD  
**Official course:** [Coursera](https://www.coursera.org/learn/statistical-genomics)

Genomic measurements are affected by biological variation, experimental conditions and technical noise. This course introduces statistical approaches for separating meaningful biological patterns from variation and evaluating the strength of evidence in genomic studies.

| Module | Main topics |
|---|---|
| 1 | Reproducibility, R Markdown, experimental design, exploratory analysis, transformations and clustering |
| 2 | Preprocessing, normalisation, linear models and batch effects |
| 3 | Logistic and count regression, generalized linear models, permutation tests, p-values and multiple testing |
| 4 | Gene set enrichment and workflows for RNA-seq, ChIP-seq, DNA methylation, GWAS and eQTL studies |

**Learning outcome:** Select appropriate statistical methods for genomic data, assess uncertainty, account for confounding and multiplicity, and communicate results through reproducible analyses.

## Tools and Technologies

| Tool or technology | Application |
|---|---|
| Python and Biopython | Biological sequence processing and computational algorithms |
| Jupyter / IPython | Interactive computational notebooks |
| R and R Markdown | Statistical analysis, visualisation and reproducible reporting |
| Bioconductor | Genomic data structures, annotations and omics analysis |
| Unix/Linux and shell scripting | File processing and workflow automation |
| Bowtie, BWA, SAMtools and BCFtools | Read alignment, alignment processing and variant analysis |
| Integrated Genomics Viewer (IGV) | Interactive exploration of genomic tracks |
| Git and GitHub | Version control and computational documentation |

Common genomic formats relevant to these workflows include FASTA (sequences), FASTQ (reads and quality scores), SAM/BAM (alignments), VCF (variants), and BED/GFF/GTF (genomic features and intervals).

## Genomic Analysis Workflow

A typical sequencing analysis begins with a biological question and proceeds through data generation, quality assessment, computational processing and interpretation. The appropriate workflow depends on the assay and research objective.

```mermaid
flowchart TD
    A[Biological question and experimental design] --> B[Sequencing data: FASTQ]
    B --> C[Quality assessment and preprocessing]
    C --> D[Read alignment or appropriate quantification]
    D --> E[DNA variant analysis]
    D --> F[RNA expression analysis]
    E --> G[Statistical evaluation and interpretation]
    F --> G
    G --> H[Reproducible reporting]
```

Reference-based DNA analysis may generate SAM/BAM alignments and VCF variant records, while RNA-seq analysis may generate transcript annotations or gene-level count matrices. Not all RNA-seq workflows require genomic alignment. Statistical analysis should account for experimental design, technical variation and uncertainty; computational outputs alone do not establish biological causality.

## Repository Structure

The following directory layout describes the subject areas and intended organisation of the repository. The three detailed tutorial collections are linked above; additional teaching and research directories may be developed separately.

```text
Genomic_Data_Science/
├── README.md
├── .gitignore
├── introduction-to-genomic-technologies/
├── python-for-genomic-data-science/
├── algorithms-for-dna-sequencing/
├── command-line-tools-for-genomic-data-science/
├── 05-bioconductor-for-genomic-data-science/
├── 06-statistics-for-genomic-data-science/
├── projects/
└── resources/
```

Each developed laboratory collection contains documentation and executable scripts organised by topic. Synthetic data generators provide small local examples where needed. The `projects/` and `resources/` directories are intended for supplementary research exercises and reference material.

## Laboratory Setup

The introductory Python and shell laboratories require Python 3 and a Unix-compatible shell. Specialist genomic software and Biopython are required only for the relevant laboratories; R and Bioconductor are associated with the corresponding curriculum topics.

From the repository root, enter the desired course directory and consult its README for installation requirements and execution commands. For example:

```bash
cd python-for-genomic-data-science
python3 generate_demo_data.py
python3 01-overview-of-python/01_plan_gc_content.py
```

Use the course-specific instructions for dependencies, generated data and tests. External database queries require network access and may return different results over time. Do not submit private or controlled-access sequences to public services.

## Research Applications

The curriculum provides methodological foundations for computational biology, cancer genomics, transcriptomics, statistical genetics and biomedical data science. The following are potential research extensions rather than claims of completed research.

| Research area | Illustrative investigation | Relevant methodology |
|---|---|---|
| Sequence composition | Compare nucleotide composition across biological sequences | FASTA parsing, GC content, descriptive statistics |
| Computational genomics | Evaluate exact and approximate matching on simulated sequence data | Indexing, dynamic programming, algorithmic complexity |
| Sequencing workflows | Construct a reproducible reference-based analysis pipeline | Quality assessment, alignment, variant processing |
| Transcriptomics | Investigate expression differences between experimental conditions | R, Bioconductor, normalisation and statistical modelling |
| Statistical genomics | Assess uncertainty in high-dimensional biological comparisons | Experimental design, regression, multiple-testing correction |

Single-cell and spatial transcriptomics represent further extensions that require additional methodological training, assay-specific data processing and validation.

## Reproducibility and Methodological Standards

Computational examples should document their input data, software dependencies, relevant parameters, execution commands and output interpretation. For analyses of public biological datasets, record the accession identifier, data provenance, reference genome or annotation version, and applicable usage terms.

- Distinguish synthetic demonstrations from empirical biological analyses.
- Report coordinate conventions, sequence orientation and the treatment of ambiguous nucleotides when relevant.
- Identify experimental assumptions, quality-control procedures and statistical limitations.
- Distinguish actual execution results from illustrative or software-dependent expected outputs.
- Use version control and avoid committing large, restricted or sensitive datasets, credentials or personally identifiable information.

Successful execution on small examples demonstrates the behaviour of the teaching implementations under those conditions; it does not establish clinical validity or performance on large-scale datasets.

## References and Academic Attribution

The curricular foundation is the [Genomic Data Science Specialization](https://www.coursera.org/specializations/genomic-data-science), Johns Hopkins University, Coursera. The official course links are provided in the curriculum above.

The following instructors are acknowledged for their contributions to the source curriculum.

| Instructor | Teaching contribution |
|---|---|
| Steven Salzberg, PhD | Genomics foundations and computational programming |
| Jeff Leek, PhD | Genomic data science foundations, statistical analysis and reproducible research |
| Mihaela Pertea, PhD | Python programming for biological data |
| Ben Langmead, PhD | Computational methods for sequence matching, alignment and assembly |
| Jacob Pritt | DNA sequencing algorithms and their implementation |
| Liliana Florea, PhD | Command-line bioinformatics and sequencing workflows |
| Kasper Daniel Hansen, PhD | R, Bioconductor and genomic data representation |

The supplementary tutorials, explanations and computational examples are educational adaptations, developed with AI-assisted drafting and documentation. They are not official course materials, graded submissions or original research findings. Restricted lecture content, assessment prompts, graded solutions and restricted datasets are not intended for public redistribution. Third-party software and data remain subject to their applicable licences and data-use conditions. See [Coursera's Terms of Use and Honor Code](https://www.coursera.org/about/terms).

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
