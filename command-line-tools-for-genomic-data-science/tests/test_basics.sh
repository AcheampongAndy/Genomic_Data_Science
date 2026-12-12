#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
python3 generate_demo_data.py >/dev/null
bash -n 01-basic-unix-commands/01_shell.sh
bash -n 01-basic-unix-commands/02_paths.sh
bash -n 01-basic-unix-commands/03_wildcards.sh
bash -n 01-basic-unix-commands/04_file_operations.sh
bash -n 01-basic-unix-commands/05_inspect.sh
bash -n 01-basic-unix-commands/06_count.sh
bash -n 01-basic-unix-commands/07_redirection.sh
bash -n 01-basic-unix-commands/08_query.sh
bash -n 01-basic-unix-commands/09_compare.sh
bash -n 01-basic-unix-commands/10_archive.sh
bash -n 01-basic-unix-commands/11_gene_variants.sh
bash -n 01-basic-unix-commands/12_condition_sets.sh
bash -n 02-sequences-and-genomic-features/01_biology.sh
bash -n 02-sequences-and-genomic-features/02_sequence_formats.sh
bash -n 02-sequences-and-genomic-features/03_annotation.sh
bash -n 02-sequences-and-genomic-features/04a_alignment_sam.sh
bash -n 02-sequences-and-genomic-features/04b_flag_cigar.sh
bash -n 02-sequences-and-genomic-features/05_extract_sequence.sh
bash -n 02-sequences-and-genomic-features/06_resources.sh
bash -n 02-sequences-and-genomic-features/07_samtools_basics.sh
bash -n 02-sequences-and-genomic-features/08_samtools_view.sh
bash -n 02-sequences-and-genomic-features/09_bedtools_intersect.sh
bash -n 02-sequences-and-genomic-features/10_bedtools_conversion.sh
bash -n 03-alignment-and-sequence-variation/01_variation.sh
bash -n 03-alignment-and-sequence-variation/02_pileup_format.sh
bash -n 03-alignment-and-sequence-variation/03_vcf.sh
bash -n 03-alignment-and-sequence-variation/04_bowtie2.sh
bash -n 03-alignment-and-sequence-variation/05_bwa.sh
bash -n 03-alignment-and-sequence-variation/06_mpileup.sh
bash -n 03-alignment-and-sequence-variation/07_bcftools.sh
bash -n 03-alignment-and-sequence-variation/08_variant_pipeline.sh
bash -n 04-tools-for-transcriptomics/01_transcriptome.sh
bash -n 04-tools-for-transcriptomics/02_rna_seq.sh
bash -n 04-tools-for-transcriptomics/03a_splice_mapping.sh
bash -n 04-tools-for-transcriptomics/03b_workflow_scripts.sh
bash -n 04-tools-for-transcriptomics/04_assembly.sh
bash -n 04-tools-for-transcriptomics/05_differential.sh
bash -n 04-tools-for-transcriptomics/06a_igv_prepare.sh
bash -n 04-tools-for-transcriptomics/06b_igv_inspect.sh
bash 01-basic-unix-commands/01_shell.sh >/dev/null
bash 01-basic-unix-commands/02_paths.sh >/dev/null
bash 01-basic-unix-commands/03_wildcards.sh >/dev/null
bash 01-basic-unix-commands/04_file_operations.sh >/dev/null
bash 01-basic-unix-commands/05_inspect.sh >/dev/null
bash 01-basic-unix-commands/06_count.sh >/dev/null
bash 01-basic-unix-commands/07_redirection.sh >/dev/null
bash 01-basic-unix-commands/08_query.sh >/dev/null
bash 01-basic-unix-commands/09_compare.sh >/dev/null
bash 01-basic-unix-commands/10_archive.sh >/dev/null
bash 01-basic-unix-commands/11_gene_variants.sh >/dev/null
bash 01-basic-unix-commands/12_condition_sets.sh >/dev/null
bash 02-sequences-and-genomic-features/01_biology.sh >/dev/null
bash 02-sequences-and-genomic-features/02_sequence_formats.sh >/dev/null
bash 02-sequences-and-genomic-features/03_annotation.sh >/dev/null
bash 02-sequences-and-genomic-features/04a_alignment_sam.sh >/dev/null
bash 02-sequences-and-genomic-features/04b_flag_cigar.sh >/dev/null
bash 02-sequences-and-genomic-features/05_extract_sequence.sh >/dev/null
bash 02-sequences-and-genomic-features/06_resources.sh >/dev/null
bash 03-alignment-and-sequence-variation/01_variation.sh >/dev/null
bash 03-alignment-and-sequence-variation/02_pileup_format.sh >/dev/null
bash 03-alignment-and-sequence-variation/03_vcf.sh >/dev/null
bash 04-tools-for-transcriptomics/01_transcriptome.sh >/dev/null
bash 04-tools-for-transcriptomics/02_rna_seq.sh >/dev/null
bash 04-tools-for-transcriptomics/03b_workflow_scripts.sh >/dev/null
bash 04-tools-for-transcriptomics/05_differential.sh >/dev/null
bash 04-tools-for-transcriptomics/06b_igv_inspect.sh >/dev/null

test "$(cut -f1 demo_data/toy.genes | sort -u | wc -l)" -eq 5
test "$(cut -f2 demo_data/toy.genes | sort -u | wc -l)" -eq 7
test "$(comm -12 results/A.ids results/B.ids | comm -12 - results/C.ids | wc -l)" -eq 2
test "$(comm -23 results/A.ids results/B.ids | comm -23 - results/C.ids | wc -l)" -eq 0
python3 - <<'EOF'
from pathlib import Path
for name in ['dna.fq','rna.fq']:
    lines = (Path('demo_data') / name).read_text().splitlines()
    assert len(lines) % 4 == 0
    for i in range(0,len(lines),4):
        assert lines[i].startswith('@')
        assert lines[i+2] == '+'
        assert len(lines[i+1]) == len(lines[i+3])
print('FASTQ record and quality-length checks passed.')
EOF
echo "All 39 lesson scripts passed Bash syntax checks."
echo "All 27 standard shell/Python lessons ran successfully."
echo "Gene counts and condition-set assertions passed."
