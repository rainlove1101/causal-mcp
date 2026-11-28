*_sumstats.zip contains all summary statistics for cis-SNPs-eGene by jaxQTL negative binomial (negbinom) and linear (lm) model respectively: 
In each zip file, results are stored by chunks of genes in parquet files. Specifically, in each cell type directory, the file name denotes chunk_*.{eqtl model}.cis_qtl_pairs.{chr}.wald.parquet
cis-SNP is defined by +-500kb around TSS.
allcells/ are "bulk" eQTL mapping results, where "bulk" data for each gene is created by summing gene expression counts across cell types.

Description of column in each parquet file:
snp: format as "chr*_position_ref_alt_b37"
pos: SNP position (in hg19/grch37), same as in above
a0: alternative allele (effect allele)
a1: reference allele 
phenotype_id: gene ENSG id
tss: transcription starting site
tss_distance: distance of cis-SNP to TSS of corresponding gene.
af: allele frequency of alternative allele.
ma_count: minor allele count
pval_nominal: p value of Wald test (full eQTL model)
slope and slope_se are with respect to alternative allele.
converged: whether GLM model converged
alpha: overdispersion estimate for negbinom only, i.e., all zeros for linear model.


all fine-mapping results for eGenes identified by jaxqtl-negbinom model:
For every eGene identified by our jaxQTL approach (negbinomial model) in each cell type, we used SuSiE summary statistics method to perform fine-mapping across 14 cell types + bulk (i.e., sum counts over all cells per gene). The tar.gz file contains eGene-cell type pair results with file name {geneid}.{celltype}.*.tsv.gz. Each file contains snpid, chr, pos (hg19), pip, and cs*. The last columns cs* are binary indicators (0/1) for whether a snp is in each 95% credible set. 


