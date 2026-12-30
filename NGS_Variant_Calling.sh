#!/usr/bin/env bash

#===============================================================================
## DESCRIPTION -----------------------------------------------------------------
#===============================================================================
# Script used to perform variant calling analysis of a trio (child, mother,
# father) from paired-end NGS reads
#
# Unzip data and check quality of FASTQ files
# Build a reference genome (hg38, chr22 and chrM)
# Map reads using BWA-MEM
# Convert, sort and index alignments using SAMtools
# Call and filter variants using BCFtools
# Select candidate de novo variants in the child
# Annotate variants using Ensembl VEP (web interface)
# Select protein-altering variants and check their frequency in gnomAD
#
# Usage:
#   bash NGS_Variant_Calling.sh              run the whole pipeline
#   bash NGS_Variant_Calling.sh annotation   only process the VEP output
#
# Data are not publicly available



#===============================================================================
## SETUP -----------------------------------------------------------------------
#===============================================================================

set -euo pipefail

STEP="${1:-all}"
case "$STEP" in
  all|annotation) ;;
  *) echo "Unknown step: ${STEP} (use all or annotation)" >&2; exit 1 ;;
esac

#===============================================================================
## PROJECT INFO -----------------------------------------------------------------------
#===============================================================================

DATA_DIR="DATA"                     # contains <sample>.R1.fq.gz and R2
REF_DIR="Reference"
SAVE_DIR="Saves"
SAMPLES=("child" "mother" "father") # child must be the first sample
VEP_FILE="${SAVE_DIR}/vep_output.vcf"
ANALYSIS_VCF="${SAVE_DIR}/variants.filtered.vcf.gz" # VCF file to explore and annotate
REGION="chr22:44736211-44737211"    # region of interest
POSITIONS=()                        # variants to inspect, e.g. ("chr2 12345")
MIN_QUAL=20                         # minimum variant quality
MIN_DP=10                           # minimum read depth in each sample
MIN_GQ=20                           # minimum genotype quality in each sample

# Add BWA and SAMtools to PATH if needed
# export PATH="/usr/local/opt/sam_bwa_20200917/bin:${PATH}"

################################################################################
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
################################################################################

REF="${REF_DIR}/ref.fa"

# Create required directories
mkdir -p "$REF_DIR" "$SAVE_DIR"

if [ "$STEP" = "all" ]; then

# Check that tools are installed
which bwa samtools bcftools

# Unzip data
if [ -f "DATA.zip" ] && [ ! -d "$DATA_DIR" ]; then
  unzip DATA.zip
fi



#===============================================================================
## QUALITY CONTROL OF FASTQ FILES ----------------------------------------------
#===============================================================================

for S in "${SAMPLES[@]}"; do
  R1="${DATA_DIR}/${S}.R1.fq.gz"
  R2="${DATA_DIR}/${S}.R2.fq.gz"

  # Number of lines must be a multiple of 4 and identical in R1 and R2
  N1=$(gunzip -c "$R1" | wc -l)
  N2=$(gunzip -c "$R2" | wc -l)
  if [ $((N1 % 4)) -ne 0 ] || [ $((N2 % 4)) -ne 0 ] || [ "$N1" -ne "$N2" ]; then
    echo "Error: corrupted or unpaired FASTQ files for ${S}" >&2
    exit 1
  fi
  echo "${S}: $((N1 / 4)) read pairs"

  # Check read pairing
  if ! cmp -s <(gunzip -c "$R1" | awk 'NR%4==1 {sub(/\/[12]$/, "", $1); print $1}') \
              <(gunzip -c "$R2" | awk 'NR%4==1 {sub(/\/[12]$/, "", $1); print $1}'); then
    echo "Error: read names differ between R1 and R2 for ${S}" >&2
    exit 1
  fi

  # FastQC report (optional)
  if command -v fastqc > /dev/null; then
    fastqc -o "$SAVE_DIR" "$R1" "$R2"
  fi

  # Read length (first read)
  gunzip -c "$R1" | paste - - - - | cut -f 2 | awk 'NR<=1' | tr -d '\n' | wc -c

  # Composition of the first base of reads (including N)
  gunzip -c "$R1" | paste - - - - | cut -f 2 | cut -c 1 | sort | uniq -c

  # Quality characters observed (Phred+33 encoding)
  gunzip -c "$R1" | paste - - - - | cut -f 4 | grep -o . | sort -u | tr -d '\n'
  echo
done



#===============================================================================
## REFERENCE GENOME ------------------------------------------------------------
#===============================================================================

# Download chromosomes 22 and M (hg38) from UCSC
URL="http://hgdownload.cse.ucsc.edu/goldenPath/hg38/chromosomes"
for CHR in chr22 chrM; do
  if [ ! -f "${REF_DIR}/${CHR}.fa" ]; then
    wget -O "${REF_DIR}/${CHR}.fa.gz" "${URL}/${CHR}.fa.gz"
    gunzip "${REF_DIR}/${CHR}.fa.gz"
  fi

  # Chromosome length
  echo "${CHR} length:"
  grep -v '>' "${REF_DIR}/${CHR}.fa" | tr -d '\n' | wc -c
done

# First line of chr22 without N (N = unassembled regions)
grep -v '>' "${REF_DIR}/chr22.fa" | awk '!/[Nn]/ && !found {print NR ":" $0; found=1}'

# Concatenate and index the reference
cat "${REF_DIR}/chr22.fa" "${REF_DIR}/chrM.fa" > "$REF"
bwa index "$REF"
ls "$REF".*
samtools faidx "$REF"

# Extract the region of interest from the reference
samtools faidx "$REF" "$REGION"



#===============================================================================
## MAPPING ---------------------------------------------------------------------
#===============================================================================

for S in "${SAMPLES[@]}"; do

  ## ALIGNMENT - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  bwa mem -R "@RG\tID:${S}\tSM:${S}" "$REF" \
    "${DATA_DIR}/${S}.R1.fq.gz" "${DATA_DIR}/${S}.R2.fq.gz" \
    > "${SAVE_DIR}/${S}_unsorted.sam"

  # File type, header and number of alignments
  file "${SAVE_DIR}/${S}_unsorted.sam"
  grep '^@' "${SAVE_DIR}/${S}_unsorted.sam"
  grep -v -c '^@' "${SAVE_DIR}/${S}_unsorted.sam"

  # Columns of the first alignment
  grep -v '^@' "${SAVE_DIR}/${S}_unsorted.sam" | awk 'NR<=1' | tr '\t' '\n' | cat -n

  # FLAG distribution
  grep -v '^@' "${SAVE_DIR}/${S}_unsorted.sam" | cut -f 2 | sort | uniq -c |
    sort -n

  ## BAM CONVERSION, SORTING AND INDEXING  - - - - - - - - - - - - - - - - - - -
  samtools view -O BAM -o "${SAVE_DIR}/${S}_unsorted.bam" \
    "${SAVE_DIR}/${S}_unsorted.sam"
  samtools sort -T "${SAVE_DIR}/tmp" -O BAM -o "${SAVE_DIR}/${S}.bam" \
    "${SAVE_DIR}/${S}_unsorted.bam"
  samtools index "${SAVE_DIR}/${S}.bam"

  # Check header, content and mapping positions
  ls -lh "${SAVE_DIR}/${S}.bam"
  samtools view -H "${SAVE_DIR}/${S}.bam"
  samtools view "${SAVE_DIR}/${S}.bam" | awk 'NR<=5'
  samtools view "${SAVE_DIR}/${S}.bam" | cut -f 3,4 | awk 'NR<=10'

  # Reads mapped in the region of interest
  samtools view "${SAVE_DIR}/${S}.bam" "$REGION"

  # Mapping statistics
  samtools flagstat "${SAVE_DIR}/${S}.bam"

  # Remove intermediate files
  rm "${SAVE_DIR}/${S}_unsorted.sam" "${SAVE_DIR}/${S}_unsorted.bam"
done

# To visualize alignments against the reference (interactive):
# samtools tview Saves/child.bam Reference/ref.fa



#===============================================================================
## VARIANT CALLING -------------------------------------------------------------
#===============================================================================

BAMS=()
for S in "${SAMPLES[@]}"; do
  BAMS+=("${SAVE_DIR}/${S}.bam")
done

bcftools mpileup --output-type b --fasta-ref "$REF" \
  -a 'FORMAT/AD,FORMAT/DP' --output "${SAVE_DIR}/mutations.bcf" "${BAMS[@]}"

bcftools call --ploidy GRCh38 --multiallelic-caller --variants-only \
  -f GQ,GP --output-type z -o "${SAVE_DIR}/variants.vcf.gz" \
  "${SAVE_DIR}/mutations.bcf"

## FILTERING - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Quality and depth filters
FILTERED="${SAVE_DIR}/variants.filtered.vcf.gz"
PASS="N_PASS(FMT/DP>=${MIN_DP} && FMT/GQ>=${MIN_GQ})=${#SAMPLES[@]}"
bcftools view -i "QUAL>=${MIN_QUAL}" "${SAVE_DIR}/variants.vcf.gz" |
  bcftools view -i "$PASS" --output-type z -o "$FILTERED"

## CANDIDATE DE NOVO VARIANTS  - - - - - - - - - - - - - - - - - - - - - - - - -
# Present in child, absent in both parents
# Sample order: child, mother, father
DENOVO="${SAVE_DIR}/denovo_candidates"
bcftools view -i 'GT[0]="alt" && GT[1]="RR" && GT[2]="RR"' --output-type z \
  -o "${DENOVO}.vcf.gz" "$FILTERED"

# Export genotypes (GT:DP:GQ)
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT:%DP:%GQ]\n' \
  "${DENOVO}.vcf.gz" > "${DENOVO}.tsv"
wc -l "${DENOVO}.tsv"


#===============================================================================
## VARIANT STATISTICS ----------------------------------------------------------
#===============================================================================

VCF="$ANALYSIS_VCF"

# Display file and header
bcftools view "$VCF" | awk 'NR<=50'
bcftools view -h "$VCF"

# Reference genome used for alignment
bcftools view -h "$VCF" | grep "reference" || echo "No reference in header"

# Inspect selected variants
for P in ${POSITIONS[@]+"${POSITIONS[@]}"}; do
  read -r CHR POS <<< "$P"
  bcftools view -H "$VCF" | awk -v c="$CHR" -v p="$POS" '$1==c && $2==p'
done

# Total number of variants
bcftools view -H "$VCF" | wc -l

# Number of C>T substitutions
bcftools view -H "$VCF" | awk '$4=="C" && $5=="T"' | wc -l

# Heterozygous and homozygous variants in the child (column 10)
bcftools view -H "$VCF" | awk '$10 ~ /^0[\/|]1/' | wc -l
bcftools view -H "$VCF" | awk '$10 ~ /^1[\/|]1/' | wc -l

# SNP / INDEL counts, Ts/Tv ratio and depth distribution
bcftools stats "$VCF" > "${SAVE_DIR}/variants_stats.txt"



fi



#===============================================================================
## ANNOTATION AND SELECTION OF VARIANTS ----------------------------------------
#===============================================================================

# Manual step: upload the analysed VCF file to https://www.ensembl.org/Tools/VEP
#   Species             : Homo sapiens (GRCh38)
#   Transcript database : RefSeq transcripts
#   Identifiers         : Gene symbol, Transcript version, HGVS
# Download the results in VCF format as Saves/vep_output.vcf and run again the
# commands of this section

if [ -f "$VEP_FILE" ]; then

  # Missense variants (CHROM POS ID REF ALT)
  grep -v '^#' "$VEP_FILE" | grep 'missense_variant' | cut -f 1-5 || true

  # Keep protein altering variants (CHROM POS ID REF ALT GENE CONSEQUENCE)
  # CSQ fields are defined in the VCF header
  awk -F '\t' -v OFS='\t' '
    /^##INFO=<ID=CSQ,/ {
      fmt = $0
      sub(/.*Format: /, "", fmt)
      sub(/".*/, "", fmt)
      k = split(fmt, name, "|")
      for (i = 1; i <= k; i++) col[name[i]] = i
    }
    !/^#/ {
      if (!("Consequence" in col) || !("SYMBOL" in col)) {
        print "Error: CSQ header without Consequence or SYMBOL" > "/dev/stderr"
        exit 1
      }
      n = split($8, info, ";")
      for (i = 1; i <= n; i++) {
        if (info[i] !~ /^CSQ=/) continue
        m = split(substr(info[i], 5), csq, ",")
        for (j = 1; j <= m; j++) {
          split(csq[j], f, "|")
          if (f[col["Consequence"]] ~ /missense|stop_gained|frameshift|splice_(donor|acceptor)/)
            print $1, $2, $3, $4, $5, f[col["SYMBOL"]], f[col["Consequence"]]
        }
      }
    }' "$VEP_FILE" > "${SAVE_DIR}/Candidate_Variants.tmp"
  sort -u "${SAVE_DIR}/Candidate_Variants.tmp" > "${SAVE_DIR}/Candidate_Variants.txt"
  rm "${SAVE_DIR}/Candidate_Variants.tmp"

  cat "${SAVE_DIR}/Candidate_Variants.txt"

else
  echo "VEP output not found: annotate ${VCF} first"
fi

# Manual step: check the allele frequency of each candidate variant in
# https://gnomad.broadinstitute.org (rare variants: allele frequency < 1 %)
