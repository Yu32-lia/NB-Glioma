# Neuroblastoma and glioma | Core analyses

## 1. Genetic correlation

Use Bash and a Python environment compatible with LDSC 1.0.1. 

    bash 01_LDSC.sh NB.tsv glioma.tsv ldsc ref results/ldsc/all_all

Both GWAS files must already exclude GRCh38 chr6:25,000,000–34,000,000. Provide SNP (rsID), A1 (effect allele), A2, BETA (signed effect for A1), P and N (per-variant sample size). 

## 2. Conditional FDR

Use R 4.4.3 with data.table and [cfdr.pleio](https://github.com/alexploner/cfdr.pleio) 0.0.0.9100. 

    Rscript 02_condFDR.R NB.tsv glioma.tsv Reference_EUR results/cfdr/all_all

Supply GRCh38 SNP, CHR, BP, A1, A2, BETA and P. 

## 3. Expression and survival

Use R and the survival package. 

    Rscript 03_transcriptomic_analysis.R SEQC SEQC.tsv results/SEQC
    Rscript 03_transcriptomic_analysis.R Kocak Kocak.tsv results/Kocak

| Column | Prepared value |
| --- | --- |
| ID | Unique, de-identified patient key |
| CELF2, USP6NL | Numeric log2 expression, SEQC log2 RPM (NM_006561 and NM_014688, respectively) or Kocak log2 normalized intensity |
| INSS4 | 1 for stage 4, 0 for stages 1–3 or 4S |
| Age18 | Original binary age group, 1 for older. Preserve the source cohort's coding at 18 months. |
| MYCN_amp | 1 for amplified, 0 for non-amplified |
| HighRisk | SEQC only, 1 for high risk and 0 otherwise |
| EFS_days, OS_days | Follow-up in days for each endpoint |
| EFS, OS | 1 for an event and 0 for censoring |

