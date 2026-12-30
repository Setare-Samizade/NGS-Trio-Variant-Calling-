# NGS-Variant-Calling

Bash workflow for targeted variant calling from paired-end human NGS data of a trio (child, mother, father), restricted to chromosome 22 and the mitochondrial genome (GRCh38/hg38).

## Workflow

1. Quality control of FASTQ files (integrity, read pairing, optional FastQC)
2. Reference genome preparation (chr22 and chrM, UCSC)
3. Read mapping with BWA-MEM
4. BAM conversion, sorting and indexing with SAMtools
5. Joint variant calling, per-sample depth and genotype quality filtering and de novo candidate selection with BCFtools
6. Variant statistics and inspection
7. Variant annotation with Ensembl VEP (web interface)
8. Selection of protein-altering variants and frequency check in gnomAD

Steps 6 to 8 can be applied to any VCF file by changing `ANALYSIS_VCF` in the script.

## Requirements

Bash, wget, unzip, BWA, SAMtools and BCFtools. FastQC is optional.

## Input data

The data are not publicly available and are not included in this repository.

The script expects these files in a `DATA/` folder:

- `child.R1.fq.gz` and `child.R2.fq.gz`
- `mother.R1.fq.gz` and `mother.R2.fq.gz`
- `father.R1.fq.gz` and `father.R2.fq.gz`

## Usage

```bash
bash NGS_Variant_Calling.sh              # whole pipeline
bash NGS_Variant_Calling.sh annotation   # only process the VEP output
```

Reference files are written to `Reference/` and results to `Saves/`.

## Limitations

- Only chr22 and chrM are used as reference, not the whole genome.
- VEP annotation and gnomAD frequency checks are manual steps.
- De novo candidates are selected from genotypes (not with a trio-aware calling model) and need further validation.
- Other inheritance models are not analysed.
