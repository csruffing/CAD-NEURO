# Post-GWAS Toolkit

Scripts for analyzing GWAS (genome-wide association study) summary statistics:
- liftover/  Convert genome coordinates between builds (GRCh37 and GRCh38)
- ldsc/      LDSC (LD score regression): heritability and genetic correlation
- sldsc/     S-LDSC (stratified LDSC): which cell types carry heritability
- conjfdr/   conjFDR (conjunctional false discovery rate): shared loci between two traits
- finemap/   Turn SuSiE fine-mapping output into BED files
- coloc/     Filter colocalization results
- smr/       SMR (summary-data Mendelian randomization) and HEIDI (heterogeneity test)

Set paths in config.sh before running anything.
