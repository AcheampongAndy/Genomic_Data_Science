# Python for Genomic Data Science

**Institution:** Johns Hopkins University  
**Platform:** Coursera  
**Specialization:** Genomic Data Science  
**Instructors:** Mihaela Pertea and Steven L. Salzberg  
**Course:** [Python for Genomic Data Science](https://www.coursera.org/learn/python-genomics)  
**Status:** Completed — December 3, 2026  
**Certificate:** [View course certificate](https://coursera.org/verify/0WJS681UUCKP)

## About this course

This course introduces Python programming and shows how it can be used to solve problems in molecular biology and genomics. It starts with basic programming and gradually introduces ways to work with DNA sequences, proteins, genomic files and bioinformatics tools.

This folder contains practice problems and Python scripts based on the course lectures. The problems are written in simple language, and each one links to a separate `.py` file. The examples use small, illustrative sequences and data so that beginners can follow them. I also completed a modular Python project that brings together FASTA processing, sequence statistics, open reading frame analysis and repeat detection.

## How to use this folder

Open a terminal in this course folder. Python 3 is required. Read a problem, open its linked solution, and run the command shown below it. The sample FASTA file is included. Only the Biopython examples require an additional Python package.

To install Biopython (for Topic 8):

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install biopython
```

## Course content

1. [Overview of Python](#1-overview-of-python)
2. [First Steps Toward Programming](#2-first-steps-toward-programming)
3. [Data Structures](#3-data-structures)
4. [Ifs and Loops](#4-ifs-and-loops)
5. [Functions](#5-functions)
6. [Modules and Packages](#6-modules-and-packages)
7. [Communicating with the Outside](#7-communicating-with-the-outside)
8. [Biopython](#8-biopython)
9. [Final project: DNA sequence analysis](#9-final-project-dna-sequence-analysis)

## 1. Overview of Python

Python is a programming language used to automate tasks, analyse data and solve scientific problems. In genomics, it can help us count DNA bases, search for patterns and process large files.

Before writing a program, it helps to identify the input, decide what to do with it and describe the expected output. This is called planning an algorithm. Pseudocode describes those steps in ordinary language before we turn them into actual code.

### Problem 1.1: Plan a program to calculate GC content

Plan a program to calculate the percentage of G and C bases in ATGCGCTA. Write the steps first, then turn them into a program.

**Solution:** [01_plan_gc_content.py](01-overview-of-python/01_plan_gc_content.py)

Run: `python3 01-overview-of-python/01_plan_gc_content.py`

**Expected result:** 50.0%

Plan: count G and C, divide by the number of bases, multiply by 100, then display the result.

### Problem 1.2: Run a first Python program

Write a program that displays the message Hello, genomics! on the screen.

**Solution:** [02_hello_genomics.py](01-overview-of-python/02_hello_genomics.py)

Run: `python3 01-overview-of-python/02_hello_genomics.py`

**Expected result:** Hello, genomics!

## 2. First Steps Toward Programming

This part covers numbers, strings, variables, basic operations, user input and the first DNA analysis program.

### Problem 2.1: Use Python as a calculator

Use Python to add, subtract, multiply and divide 8 and 4. Also try powers, floor division, remainders and order of operations.

**Solution:** [01_arithmetic.py](02-first-steps-toward-programming/01_arithmetic.py)

Run: `python3 02-first-steps-toward-programming/01_arithmetic.py`

**Expected result:** 12, 4, 32, 2.0, 64, 3, 2, 11

### Problem 2.2: Understand basic data types

Find the Python data types of 12, 2.5, 2 + 3j, the DNA string ATGC and True.

**Solution:** [02_data_types.py](02-first-steps-toward-programming/02_data_types.py)

Run: `python3 02-first-steps-toward-programming/02_data_types.py`

**Expected result:** int, float, complex, str, bool

### Problem 2.3: Work with text and variables

Join ATG and CCGTA, repeat ATG three times, and check whether ATG occurs in CCGTA. Copy a numerical variable and increase the copy by 2.

**Solution:** [03_string_variables.py](02-first-steps-toward-programming/03_string_variables.py)

Run: `python3 02-first-steps-toward-programming/03_string_variables.py`

**Expected result:** ATGCCGTA; ATGATGATG; False; 4 and 6

### Problem 2.4: Display text on separate lines

Display DNA and RNA on separate lines, use a tab between labels and sequences, and print text containing an apostrophe.

**Solution:** [04_print_text.py](02-first-steps-toward-programming/04_print_text.py)

Run: `python3 02-first-steps-toward-programming/04_print_text.py`

**Expected result:** Formatted text on separate lines.

### Problem 2.5: Extract part of a DNA sequence

Given ATGCCGTA, display its first, last and second-to-last bases, the first three bases, the remaining bases and its length.

**Solution:** [05_dna_slicing.py](02-first-steps-toward-programming/05_dna_slicing.py)

Run: `python3 02-first-steps-toward-programming/05_dna_slicing.py`

**Expected result:** A, A, T, ATG, ATG, CCGTA, 8

### Problem 2.6: Search and modify a DNA string

Use atgcgcat to count g and gc, change letter case, find the first and last gc, search for tt and replace t with u.

**Solution:** [06_string_methods.py](02-first-steps-toward-programming/06_string_methods.py)

Run: `python3 02-first-steps-toward-programming/06_string_methods.py`

**Expected result:** First gc at index 2, last at 4; tt is not found (-1).

### Problem 2.7: Calculate the GC content of a DNA sequence

Calculate the GC content of ATGCGCTA by counting G and C, dividing by the sequence length and multiplying by 100.

**Solution:** [07_gc_content.py](02-first-steps-toward-programming/07_gc_content.py)

Run: `python3 02-first-steps-toward-programming/07_gc_content.py`

**Expected result:** 50.0%

### Problem 2.8: Ask the user to enter a DNA sequence

Ask the user for a nonempty DNA sequence and calculate its GC percentage. Accept lowercase or uppercase letters.

**Solution:** [08_gc_content_input.py](02-first-steps-toward-programming/08_gc_content_input.py)

Run: `python3 02-first-steps-toward-programming/08_gc_content_input.py`

**Expected result:** For atgcgcta: GC content: 50.00%

### Problem 2.9: Convert input into the correct data type

Convert the text 25 to an integer and add 5. Try converting decimal text, a number to text, and characters to and from Unicode code points.

**Solution:** [09_type_conversion.py](02-first-steps-toward-programming/09_type_conversion.py)

Run: `python3 02-first-steps-toward-programming/09_type_conversion.py`

**Expected result:** 30, 2.5, 100, A, 65

### Problem 2.10: Format numerical and text output

Display 53.12589 to two decimal places, then practise field widths, scientific notation, octal, hexadecimal and string formatting.

**Solution:** [10_output_formatting.py](02-first-steps-toward-programming/10_output_formatting.py)

Run: `python3 02-first-steps-toward-programming/10_output_formatting.py`

**Expected result:** GC content: 53.13%

## 3. Data Structures

Genomic data often contains many sequences, gene names and numerical measurements. Lists, tuples, sets and dictionaries help organise these values.

### Problem 3.1: Store and update gene information using a list

Store a gene name and three example measurements in a list. Retrieve the name, last value and measurements, then change the name.

**Solution:** [01_gene_data_list.py](03-data-structures/01_gene_data_list.py)

Run: `python3 03-data-structures/01_gene_data_list.py`

**Expected result:** GENE1 becomes GENE2.

### Problem 3.2: Add, remove and count items in a list

Start with sample names S1 and S2. Add three samples, remove the last and first entries, count S2 and reverse the remaining list.

**Solution:** [02_list_operations.py](03-data-structures/02_list_operations.py)

Run: `python3 03-data-structures/02_list_operations.py`

**Expected result:** Final list: S4, S3, S2.

### Problem 3.3: Copy, concatenate and replace list elements

Copy the list A, C, G, T. Replace the first two elements of the copy with N, append N to a new list, and clear the copy without changing the original.

**Solution:** [03_copy_lists.py](03-data-structures/03_copy_lists.py)

Run: `python3 03-data-structures/03_copy_lists.py`

**Expected result:** Copy becomes N, G, T before clearing.

### Problem 3.4: Sort sequence lengths

Sort the sequence lengths 300, 120, 450 and 200. Compare sorting a copy with sorting the original list.

**Solution:** [04_sort_lengths.py](03-data-structures/04_sort_lengths.py)

Run: `python3 03-data-structures/04_sort_lengths.py`

**Expected result:** 120, 200, 300, 450

### Problem 3.5: Store fixed information using a tuple

Store a sample ID, a length value and a DNA string in a tuple. Retrieve the ID, remaining values and tuple length.

**Solution:** [05_tuples.py](03-data-structures/05_tuples.py)

Run: `python3 03-data-structures/05_tuples.py`

**Expected result:** sample_01; (120, 'ATGC'); 3 items

### Problem 3.6: Compare gene annotations using sets

Use sets to compare two lists of example gene annotations. Find unique, shared and different terms.

**Solution:** [06_compare_sets.py](03-data-structures/06_compare_sets.py)

Run: `python3 03-data-structures/06_compare_sets.py`

**Expected result:** Shared term: DNA repair.

### Problem 3.7: Store sequences by name using a dictionary

Store DNA motifs by name in a dictionary. Look up a motif, handle a missing key, add and update entries, and remove one entry.

**Solution:** [07_sequence_dictionary.py](03-data-structures/07_sequence_dictionary.py)

Run: `python3 03-data-structures/07_sequence_dictionary.py`

**Expected result:** Four entries remain.

## 4. Ifs and Loops

Conditional statements let programs make decisions. Loops repeat a task without writing the same instructions many times.

### Problem 4.1: Check whether a DNA sequence contains unknown bases

Check whether ATGCNNA contains N, a symbol for an unknown base. If it does, count the unknown bases.

**Solution:** [01_unknown_bases.py](04-ifs-and-loops/01_unknown_bases.py)

Run: `python3 04-ifs-and-loops/01_unknown_bases.py`

**Expected result:** Unknown bases: 2

### Problem 4.2: Work with comparison and logical operators

Practise equality, inequality, membership and logical operators with DNA strings. Compare two lists with the same contents using equality and identity.

**Solution:** [02_logical_operators.py](04-ifs-and-loops/02_logical_operators.py)

Run: `python3 04-ifs-and-loops/02_logical_operators.py`

**Expected result:** Equal contents can belong to different objects.

### Problem 4.3: Make a decision with more than two possibilities

Check atgnc for uppercase N, lowercase n or neither, using if, elif and else.

**Solution:** [03_if_elif_else.py](04-ifs-and-loops/03_if_elif_else.py)

Run: `python3 04-ifs-and-loops/03_if_elif_else.py`

**Expected result:** Lowercase unknown base found.

### Problem 4.4: Find every GT pattern using a while loop

Use a while loop to find every occurrence of GT in AGTCCGTAGT. Report zero-based positions.

**Solution:** [04_find_gt.py](04-ifs-and-loops/04_find_gt.py)

Run: `python3 04-ifs-and-loops/04_find_gt.py`

**Expected result:** 1, 5, 8

### Problem 4.5: Measure several DNA sequences using a for loop

Use a for loop to display the lengths of ATG, CGTAA and GGCC.

**Solution:** [05_sequence_lengths.py](04-ifs-and-loops/05_sequence_lengths.py)

Run: `python3 04-ifs-and-loops/05_sequence_lengths.py`

**Expected result:** 3, 5, 4

### Problem 4.6: Understand range and sequence positions

Practise range with different start, stop and step values. Then print each base of ATGC with its zero-based position.

**Solution:** [06_range_positions.py](04-ifs-and-loops/06_range_positions.py)

Run: `python3 04-ifs-and-loops/06_range_positions.py`

**Expected result:** 0 A; 1 T; 2 G; 3 C

### Problem 4.7: Detect unexpected protein characters

Check MKTQJXA against the 20 standard amino-acid letters and report any other characters and their positions.

**Solution:** [07_validate_protein.py](04-ifs-and-loops/07_validate_protein.py)

Run: `python3 04-ifs-and-loops/07_validate_protein.py`

**Expected result:** J at 4; X at 5 (X may represent an unknown residue).

### Problem 4.8: Stop a loop at the first unexpected character

Scan MKTQJXA and stop as soon as a character outside the 20 standard amino acids is found.

**Solution:** [08_break_loop.py](04-ifs-and-loops/08_break_loop.py)

Run: `python3 04-ifs-and-loops/08_break_loop.py`

**Expected result:** First unexpected character: J

### Problem 4.9: Skip unwanted characters using continue

Practise continue by skipping nonstandard characters in the toy protein MKTQJXA. Do not use this as a real biological cleaning rule without justification.

**Solution:** [09_continue_loop.py](04-ifs-and-loops/09_continue_loop.py)

Run: `python3 04-ifs-and-loops/09_continue_loop.py`

**Expected result:** MKTQA

### Problem 4.10: Find prime numbers using a nested loop

Use nested loops to find all prime numbers from 2 to 14.

**Solution:** [10_prime_numbers.py](04-ifs-and-loops/10_prime_numbers.py)

Run: `python3 04-ifs-and-loops/10_prime_numbers.py`

**Expected result:** 2, 3, 5, 7, 11, 13

### Problem 4.11: Leave a placeholder for future code

Create an if statement that checks for the absence of TAA in ATGC. Use pass as a placeholder for code to be added later.

**Solution:** [11_pass_statement.py](04-ifs-and-loops/11_pass_statement.py)

Run: `python3 04-ifs-and-loops/11_pass_statement.py`

**Expected result:** No printed output; pass does nothing.

## 5. Functions

A function groups instructions into a reusable block. It can receive arguments, perform a calculation and return a result.

### Problem 5.1: Create a reusable GC content function

Write a reusable function to calculate GC content using only known A, C, G and T bases in the denominator. Try ATGCNN and GGCC.

**Solution:** [01_gc_content_function.py](05-functions/01_gc_content_function.py)

Run: `python3 05-functions/01_gc_content_function.py`

**Expected result:** 50.0 and 100.0; return None if no known bases.

### Problem 5.2: Understand local and global variables

Write a function to measure the length of ATGC. Store the length in a local variable and return it to the caller.

**Solution:** [02_variable_scope.py](05-functions/02_variable_scope.py)

Run: `python3 05-functions/02_variable_scope.py`

**Expected result:** 4

### Problem 5.3: Check for an in-frame stop codon

Write a function to check ATGCCCTAA for an in-frame TAA, TAG or TGA stop codon. Test the three forward reading frames.

**Solution:** [03_stop_codons.py](05-functions/03_stop_codons.py)

Run: `python3 05-functions/03_stop_codons.py`

**Expected result:** True, False, False

### Problem 5.4: Reverse a DNA sequence

Reverse ATGC using slicing. Also select every second base of ATGCCG.

**Solution:** [04_reverse_sequence.py](05-functions/04_reverse_sequence.py)

Run: `python3 05-functions/04_reverse_sequence.py`

**Expected result:** CGTA and AGC

### Problem 5.5: Understand list comprehensions, split and join

Use a list comprehension to measure ATG, GGCC and ATGCGA and keep lengths of at least four. Practise splitting and joining text.

**Solution:** [05_list_comprehensions.py](05-functions/05_list_comprehensions.py)

Run: `python3 05-functions/05_list_comprehensions.py`

**Expected result:** Lengths: [3, 4, 6]; filtered: [4, 6].

### Problem 5.6: Find the complement and reverse complement of DNA

Write functions that find the complement and reverse complement of ATGC using A–T and C–G pairing.

**Solution:** [06_reverse_complement.py](05-functions/06_reverse_complement.py)

Run: `python3 05-functions/06_reverse_complement.py`

**Expected result:** TACG and GCAT

### Problem 5.7: Use a translation table to complement DNA

Use a character translation table to complement AtGcN while retaining the original letter case.

**Solution:** [07_translation_table.py](05-functions/07_translation_table.py)

Run: `python3 05-functions/07_translation_table.py`

**Expected result:** TaCgN

### Problem 5.8: Pass a variable number of arguments

Write a function that accepts any number of DNA sequences and returns their combined length. Test ATG, GGCC and TA.

**Solution:** [08_variable_arguments.py](05-functions/08_variable_arguments.py)

Run: `python3 05-functions/08_variable_arguments.py`

**Expected result:** 9

## 6. Modules and Packages

A module is a Python file containing reusable code. A package groups related modules into a directory structure.

### Problem 6.1: Save a useful DNA function in a module

Save a GC content function in a module and call it from another Python file. Try importing the entire module and importing just the function.

**Solution:** [analyse.py](06-modules-and-packages/analyse.py) and [dna_tools.py](06-modules-and-packages/dna_tools.py)

Run: `python3 06-modules-and-packages/analyse.py`

**Expected result:** 50.0 with either import.

### Problem 6.2: Find where Python looks for modules

Display the locations where Python searches for modules using sys.path.

**Solution:** [02_module_search_path.py](06-modules-and-packages/02_module_search_path.py)

Run: `python3 06-modules-and-packages/02_module_search_path.py`

**Expected result:** The paths depend on your computer.

### Problem 6.3: Organise reusable code into a package

Place the GC content function inside a bioseq package and import it in a separate script. Test it on GGCA.

**Solution:** [03_analyse_package.py](06-modules-and-packages/03_analyse_package.py) and [bioseq package](06-modules-and-packages/bioseq/)

Run: `python3 06-modules-and-packages/03_analyse_package.py`

**Expected result:** 75.0

## 7. Communicating with the Outside

Real genomic datasets are usually too large to enter manually. Python can read files, store results, receive terminal arguments and communicate with other programs.

### Problem 7.1: Write, read and append to a text file

Write ATGC into a text file, append GGCC on another line, and read the file back.

**Solution:** [01_write_read_append.py](07-communicating-with-the-outside/01_write_read_append.py)

Run: `python3 07-communicating-with-the-outside/01_write_read_append.py`

**Expected result:** ATGC and GGCC on separate lines.

### Problem 7.2: Read lines and move back to the beginning of a file

Use the file from Problem 7.1. Read the first line, return to the beginning, and print each line.

**Solution:** [02_read_lines.py](07-communicating-with-the-outside/02_read_lines.py)

Run: `python3 07-communicating-with-the-outside/02_read_lines.py`

**Expected result:** ATGC, ATGC, GGCC

Run Problem 7.1 first to create the text file.

### Problem 7.3: Handle a missing file

Attempt to open a file that does not exist and display a helpful message instead of a traceback.

**Solution:** [03_missing_file.py](07-communicating-with-the-outside/03_missing_file.py)

Run: `python3 07-communicating-with-the-outside/03_missing_file.py`

**Expected result:** The requested file was not found.

### Problem 7.4: Read DNA sequences from a FASTA file

Read the supplied sample.fa file. Join multiline sequences and store each sequence with its identifier in a dictionary. Print the sequences and lengths.

**Solution:** [04_read_fasta.py](07-communicating-with-the-outside/04_read_fasta.py)

Run: `python3 07-communicating-with-the-outside/04_read_fasta.py`

**Expected result:** sample_1 ATGCGGTA 8; sample_2 CCGGTTAA 8.

Input: [sample.fa](07-communicating-with-the-outside/sample.fa). A FASTA header begins with `>` and sequence lines follow it.

### Problem 7.5: Read a filename from the command line

Write a program that accepts a filename from the terminal and prints its contents. Handle missing arguments and file errors.

**Solution:** [show_file.py](07-communicating-with-the-outside/show_file.py)

Run: `python3 07-communicating-with-the-outside/show_file.py 07-communicating-with-the-outside/sample.fa`

**Expected result:** The contents of sample.fa.

### Problem 7.6: Filter FASTA records using command-line options

Write a command-line program that keeps FASTA sequences at or above a chosen minimum length. Add a help option using getopt.

**Solution:** [filter_fasta.py](07-communicating-with-the-outside/filter_fasta.py)

Run: `python3 07-communicating-with-the-outside/filter_fasta.py -l 8 07-communicating-with-the-outside/sample.fa`

**Expected result:** Both sample sequences pass a minimum length of 8.

For help, run `python3 07-communicating-with-the-outside/filter_fasta.py -h`.

### Problem 7.7: Use standard input, output and error streams

Read a DNA sequence from standard input and print its length to standard output. Send an error to standard error when input is empty.

**Solution:** [read_sequence.py](07-communicating-with-the-outside/read_sequence.py)

Run: `printf 'ATGC' | python3 07-communicating-with-the-outside/read_sequence.py`

**Expected result:** Length: 4 for ATGC.

### Problem 7.8: Run an external program from Python

Run the external ls command from Python using subprocess and display its return code.

**Solution:** [08_external_program.py](07-communicating-with-the-outside/08_external_program.py)

Run: `python3 07-communicating-with-the-outside/08_external_program.py`

**Expected result:** Return code 0 on success (Linux/macOS).

## 8. Biopython

[Biopython](https://biopython.org/) is a collection of Python tools for biological computation. The course introduces it through a sequence identification problem using NCBI BLAST.

### Problem 8.1: Install Biopython and check its version

Install Biopython and write a program that prints its installed version.

**Solution:** [01_biopython_version.py](08-biopython/01_biopython_version.py)

Run: `python3 08-biopython/01_biopython_version.py`

**Expected result:** Version depends on the installation.

### Problem 8.2: Search for a DNA sequence using BLAST

Use Biopython to submit a suitable public DNA sequence in FASTA format to NCBI BLAST and save the XML response.

**Solution:** [02_blast_search.py](08-biopython/02_blast_search.py)

Run: `python3 08-biopython/02_blast_search.py`

**Expected result:** Creates blast_results.xml if the online search succeeds.

Before running, place a suitable real, publicly shareable sequence in `08-biopython/query.fa`. Internet access is required. Do not submit private sequences. Follow [NCBI usage guidance](https://blast.ncbi.nlm.nih.gov/Blast.cgi). The short toy sequences used earlier are not suitable for identifying species.

### Problem 8.3: Read BLAST results and find significant matches

Read the XML file from the previous problem and display alignments with E-values below 0.01, including the matching sequences.

**Solution:** [03_read_blast_results.py](08-biopython/03_read_blast_results.py)

Run: `python3 08-biopython/03_read_blast_results.py`

**Expected result:** Results depend on the actual BLAST search; no match is guaranteed.

Run Problem 8.2 first. An E-value is the expected number of chance matches of that score or better; it is not a probability of species identity.

## 9. Final Project: DNA Sequence Analysis

**Status:** Completed as part of the course.  
**Language:** Python 3  
**Project directory:** `final_project/`

### Project overview

For my final project, I developed a command-line program to analyse DNA sequences stored in a multi-FASTA file. I wanted to apply the Python concepts covered in the course to a biological dataset, rather than write a separate script for every calculation.

The program reads sequence records, calculates sequence lengths, searches for open reading frames (ORFs) and measures the frequency of repeated DNA patterns. I divided the work into small modules so that the individual functions could be reused and tested separately. The project uses standard Python features and does not require Biopython for these analyses.

### Project structure

The following describes the local project files I worked with. 

```text
final_project/
├── index.py          # Main program and user interaction
├── sequences.py      # FASTA file reader
├── numOfRecords.py   # Record counting
├── lenSeq.py         # Sequence length analysis
├── readFrame.py      # Reading frames and ORF detection
└── repeats.py        # DNA substring frequency analysis
```

### How the modules work

| Module | Function | Responsibility |
|---|---|---|
| `sequences.py` | `sequences()` | Reads the FASTA file and associates each sequence identifier with its DNA sequence. |
| `numOfRecords.py` | `numOfRecords()` | Counts FASTA records using their headers. |
| `lenSeq.py` | `seqLength()` | Calculates sequence lengths and reports the longest and shortest records, including ties. |
| `readFrame.py` | `complement()`, `reverse_complement()`, `readFrame()` | Constructs the reverse complement and searches reading frames for complete ORFs. |
| `repeats.py` | `findRepeats()` | Counts fixed-length DNA substrings and returns those occurring more than once. |
| `index.py` | Main script | Imports the modules, accepts user input, filters the results and displays the requested summaries. |

#### FASTA reading and sequence statistics

FASTA is a text format for storing biological sequences. A record contains a header with an identifier and one or more lines of sequence data. My parser joins the sequence lines belonging to each record and stores them in a dictionary, with the sequence identifier as the key.

The record-counting module reports the number of entries in the file. The length module uses the stored sequence strings to calculate their lengths and identify the longest and shortest sequences. I also accounted for the possibility that several identifiers share the same extreme length.

#### Reading frames and open reading frames

A reading frame determines how a nucleotide sequence is divided into codons. My program searches three frames on the original strand and three on its reverse complement. The reverse complement is constructed using DNA base-pairing rules; simply reversing the original string would not represent the opposite strand correctly.

The ORF analysis searches for complete regions beginning with `ATG` and ending at the first in-frame `TAA`, `TAG` or `TGA`. It stores the strand, frame, start and end positions, length and nucleotide sequence for each region it reports. The main script then filters the results by the selected strand and frame and reports the longest ORF in the file or in a specified sequence.

I use one-based positions for reporting and include the stop codon in the length. This is a computational search for potential coding regions, not experimental evidence that a region encodes a functional protein.

#### DNA repeat analysis

The repeat module uses a sliding-window approach to examine fixed-length substrings on the forward strand. Moving the window one base at a time allows overlapping occurrences to be counted. A frequency dictionary combines the counts across records without creating substrings across record boundaries.

The main program reports the maximum frequency, the patterns that share that frequency, and the number of distinct patterns tied for the maximum. It also allows a user to look up a particular repeated substring interactively. A substring occurring only once is not retained in the repeat dictionary.

### Running the local project

From the course directory, in a private workspace containing the project scripts and a permitted FASTA file:

```bash
cd final_project
python3 index.py path/to/sequences.fasta
```

The program requests a strand (`F` or `R`), a reading frame (`1`, `2` or `3`), a sequence identifier and a repeat length. The original course task focuses on the forward strand; reverse-complement analysis is an extension I added. The repeat search remains forward-strand only. A user can enter `exit` to leave the interactive repeat lookup.

### Implementation notes and limitations

- The ORF search version developed in this project retains the earliest start before an in-frame stop and skips nested starts in the same frame. This is sufficient for finding maximum lengths under that definition, but an exhaustive ORF enumeration would need to retain nested starts as well.
- Reverse-strand positions are measured on the reverse complement, not mapped back to the original FASTA coordinates.
- The complement function handles `A`, `T`, `C`, `G` and `N`; other ambiguity symbols need additional handling.
- The main script's maximum-ORF lookup returns the first maximum if multiple ORFs tie. The repeat and sequence-length summaries explicitly account for ties.
- The current command-line workflow exits if the selected frame has no complete ORF; separating the analyses would allow repeat analysis to continue independently.

### What I learned

This project helped me combine file input, string slicing, dictionaries, sets, nested loops, conditional statements and reusable functions into a single genomic data analysis workflow. It also helped me understand the distinction between codon-based searches and overlapping substring searches, the importance of sequence orientation and coordinate conventions, and how to summarise results rather than display large raw data structures.

### Academic integrity and data use

This is my own summary of the programming work completed during the Johns Hopkins University course on Coursera. The project description uses original wording. Assessment prompts, quiz answers, assessment-specific outputs and restricted datasets are not reproduced here. The assessed implementation and assessment files should remain in a private workspace unless their public redistribution is explicitly permitted. For a public code demonstration, use independently designed exercises and synthetic or appropriately licensed sequence data. See [Coursera's Terms of Use and Honor Code](https://www.coursera.org/about/terms).

## Learning outcomes

By working through these topics, a learner can develop the ability to:

- Write and run basic Python programs for genomic data.
- Work with DNA strings and calculate GC content.
- Organise information using lists, tuples, sets and dictionaries.
- Use decisions and loops to search, check and process sequences.
- Create functions for stop codons, sequence complements and other reusable tasks.
- Understand modules, packages, file input and command-line arguments.
- Read simple FASTA files and prepare basic genomic data workflows.
- Understand how Biopython connects Python to bioinformatics tools such as BLAST.
- Combine reusable modules into a command-line workflow for sequence statistics, ORF searches and repeat analysis.

## References and academic integrity

These are AI-assisted study notes based on the course lecture slides and subtitles, with independently rewritten explanations and illustrative practice data. They cover the main programming demonstrations rather than reproduce every interactive command or lecture word for word. Older syntax and a few implementation details have been updated for Python 3. The code is stored in separate Python scripts and is intended for learning; it does not represent new research results.

- Mihaela Pertea and Steven L. Salzberg. [Python for Genomic Data Science](https://www.coursera.org/learn/python-genomics), Johns Hopkins University, Coursera. Lectures 1–8 (primary learning source).
- [Python documentation](https://docs.python.org/3/)
- [Biopython documentation](https://biopython.org/wiki/Documentation)
- [NCBI BLAST](https://blast.ncbi.nlm.nih.gov/Blast.cgi)
- [Genomic Data Science Specialization](https://www.coursera.org/specializations/genomic-data-science)
