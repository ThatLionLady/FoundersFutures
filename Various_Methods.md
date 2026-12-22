- [Founders \& Futures Analysis Methods](#founders--futures-analysis-methods)
  - [Mapping](#mapping)
  - [Calling](#calling)
- [Baseline Population Assessment](#baseline-population-assessment)
  - [Nucleotide Diversity (PIXY)](#nucleotide-diversity-pixy)
  - [Runs of Homozygosity](#runs-of-homozygosity)
  - [SNP Heterozygosity](#snp-heterozygosity)
  - [Population Structure](#population-structure)
  - [Private Alleles](#private-alleles)
  - [IDRISK](#idrisk)
  - [Relatedness](#relatedness)
- [Viability Assessment via Forward Simulations](#viability-assessment-via-forward-simulations)

# Founders & Futures Analysis Methods

## Mapping

- [PALEOMIX](https://paleomix.readthedocs.io/en/stable/) pipeline:
  - BWA-MEM v0.7.17 mapped reads to the lion reference genome.
  - Samtools (v1.18) performed fixmate, sorting, merging, and calmd
  - Picard MarkDuplicates (v2.27.4) marked PCR duplicates.

The final BAM was generated with `samtools view -bF 3328`, filtering out unmapped, secondary, supplementary, QC-fail, and duplicate reads.

## Calling

- **Per-sample variant calling**: 
  - All sites were called independently for each individual using bcftools mpileup and call (`bcftools mpileup -f LionRef.fasta -a DP,AD | bcftools call -m -f GQ,GP`), 
  - with genotype quality, read depth, and allele balance (`bcftools fill-tags -t 'FMT/AB:1=float(ssum(FMT/AD[*:1]) / FMT/DP)'`) annotations. 
  - Low-confidence variants (QUAL < 50) were removed prior to downstream analyses.
- **Multi-sample VCF generation**: 
  - Individual VCFs were merged into a single multi-sample (`VCF bcftools merge`) and multiallelic variants were decomposed into biallelic records (`bcftools norm -m-any -f LionRef.fasta`).
- **Genotype filtering**: 
  - Genotypes with sequencing depth <2× or >40× were masked as missing (`bcftools setGT -- -t q -n . -i 'FMT/DP!="." & (FMT/DP<2 | FMT/DP>40)'`), and variant summary statistics (e.g., depth and missingness) were recalculated (`bcftools fill-tags -- -t all`).
- **Variant filtering**: 
  - Indels and sex chromosome variants were excluded, and variants were filtered by missingness and total read depth. 
    - Analysis-specific VCFs were generated, including datasets permitting up to 80% missing data (for PIXY), and datasets containing only autosomal SNPs allowing up to 25% missing data (genotypes for at least 16 of 21 lions per site).

# Baseline Population Assessment

## Nucleotide Diversity ([PIXY](https://pixy.readthedocs.io/en/latest/))

π and/or d<sub>xy</sub> were calculated by cluster, source, and individual.

```sh
pixy --stats pi dxy \
    --vcf ${VCF} \
    --populations ${POPFILE} \
    --window_size 50000 \
    --n_cores 10 \
    --output_folder ${OUT_DIR} \
    --output_prefix ${OUT}
```

## Runs of Homozygosity

```sh
plink --allow-extra-chr \
      --homozyg \
      --homozyg-density 150 \
      --homozyg-gap 2000 \
      --homozyg-kb 200 \
      --homozyg-snp 30 \
      --homozyg-window-het 3 \
      --homozyg-window-missing 20 \
      --homozyg-window-snp 30 \
      --homozyg-window-threshold 0.05 \
      --out ${DIR}/ROH/${NAME} \
      --bfile ${DIR}/${NAME}
```
*Modified parameters from https://doi.org/10.1186/s12864-018-4489-0*  

## SNP Heterozygosity

```sh
vcftools --gzvcf ${VO} --het --out ${DIR}/HET/vcftools_${NAME}
```

## Population Structure 

[VCF2PCACluster](https://github.com/hewm2008/VCF2PCACluster)

```sh
VCF2PCACluster --InVCF ${VCF} --OutPut PCAs/${NAME} -InSampleGroup pop.info 
```

## Private Alleles

See [private-alleles.R](https://github.com/ThatLionLady/FoundersFutures/blob/main/private-alleles.R).
> Requires 0% missing data VCF.

## ID<sub>RISK</sub>

To calculate, in the [ID<sub>RISK</sub> folder]((https://github.com/ThatLionLady/FoundersFutures/tree/main/IDrisk)) run:
1. [Visualize-ROH-blocks.R](https://github.com/ThatLionLady/FoundersFutures/blob/main/IDrisk/Visualize-ROH-blocks.R)
2. [IDrisk-all-steps.R](https://github.com/ThatLionLady/FoundersFutures/blob/main/IDrisk/IDrisk-all-steps.R)
     > Requires **FROH.txt** from `Visualize-ROH-blocks.R` and uses the additional script `calculate-heterozygosity.sh` 

## Relatedness

[ngsRelate](https://github.com/angsd/ngsrelate)

```sh
ngsRelate -h "${VCF}" -A AF -T GT -c 1 -O "${OUT}" -p 10
```

# Viability Assessment via Forward Simulations

Genetically explicit forward simulations were done using [SLiM v4](https://messerlab.org/slim/)

See [SLiM folder](https://github.com/ThatLionLady/FoundersFutures/tree/main/SLiM) for the lion-specific models and scripts to predict population size, heterozygosity, ID<sub>risk</sub>, and relatedness of the population over a span of 20 years (cycles) in four scenarios:  
1. the South African reintroduced lions only,  
2. the population as it was at reintroduction (including the resident MOZ male),  
3. with supplementation, adding the SAB males in cycle three, and  
4. supplementing with an additional two males (LMP) in cycle six from additional data generated for this secondary supplementation event.
