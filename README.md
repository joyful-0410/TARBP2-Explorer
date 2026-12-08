# TARBP2 Cancer Bioinformatics Platform

> **🚀 Live Demo:** [Open TARBP2 Explorer](https://tarbp2-explorer.streamlit.app/)  
> Explore the interactive bioinformatics platform directly in your browser.

### An Integrated Bioinformatics Platform for Exploring TARBP2 in Human Cancers

A Python-based interactive bioinformatics platform integrating cancer gene expression analysis, tumor–normal comparisons, survival analysis, protein functional association networks, and protein structure visualization.

**Repository:** [TARBP2-Explorer](https://github.com/joyful-0410/TARBP2-Explorer)

---

## 1. Project Overview

**TARBP2 (TAR RNA Binding Protein 2)** encodes TRBP2, an RNA-binding protein involved in RNA interference (RNAi) and microRNA (miRNA) processing.

TRBP2 interacts with Dicer and participates in the regulation of small RNA processing. Given the importance of RNA regulation in cancer biology, investigating TARBP2 expression and its clinical associations may provide insights into its potential roles in different cancer types.

This project develops an interactive bioinformatics platform to explore TARBP2 using publicly available cancer datasets and computational resources.

The platform integrates multiple analytical approaches:

- Pan-cancer gene expression analysis
- Tumor versus normal tissue comparison
- Kaplan–Meier survival analysis
- Cox proportional hazards regression
- Protein functional association network exploration
- Protein structure visualization
- Integrated evidence assessment

This project focuses on computational and public-data-based research. No new wet-lab experiments were performed.

## 2. Research Objectives

The main objectives are:

1. Characterize TARBP2 expression patterns across different cancer types.
2. Compare TARBP2 expression between tumor and normal tissue samples.
3. Investigate associations between TARBP2 expression and overall survival.
4. Explore functional associations between TARBP2 and other RNA-binding or RNA-processing proteins.
5. Visualize the predicted TRBP2 protein structure and its functional regions.
6. Integrate different sources of computational evidence to explore the potential cancer-related roles of TARBP2.

## 3. Platform Features

### 3.1 TARBP2 & RNAi

Introduces the biological background of TARBP2/TRBP2, including:

- TARBP2 and TRBP2
- Dicer interaction
- miRNA maturation
- RNA interference pathways

### 3.2 Protein Structure Visualization

Provides interactive visualization of the predicted TRBP2 protein structure using `py3Dmol`.

Selected structural regions include:

| Region | Residues |
|---|---:|
| dsRBD1 | 31–96 |
| dsRBD2 | 160–226 |
| C-terminal region | 298–366 |

The structure is provided as a PDB file in the repository.

The visualization is intended for structural exploration. Predicted structural information should not be interpreted as experimental validation of protein function.

### 3.3 Cancer Expression Analysis

Explores TARBP2 expression patterns across cancer types using processed TCGA-related datasets.

The analysis includes descriptive statistics and cancer-specific expression summaries.

### 3.4 Tumor–Normal Analysis

Compares TARBP2 expression between tumor and normal tissue samples.

Depending on sample availability and pairing information, the analysis uses:

- Wilcoxon signed-rank test for paired samples
- Mann–Whitney U test for independent samples
- Benjamini–Hochberg false discovery rate (FDR) adjustment

### 3.5 Survival Analysis

Investigates the association between TARBP2 expression and overall survival (OS).

Methods include:

- Kaplan–Meier survival estimation
- Log-rank test
- Cox proportional hazards regression

### 3.6 Pan-Cancer Survival Analysis

Extends survival analysis across multiple cancer types to explore cancer-specific associations between TARBP2 expression and overall survival.

Multiple-testing correction is applied using the Benjamini–Hochberg procedure.

### 3.7 KIRC Deep Dive

Provides a detailed survival analysis of kidney renal clear cell carcinoma (KIRC).

Analytical components include:

- High- and low-expression group comparisons
- Kaplan–Meier analysis
- Univariate Cox regression
- Multivariable Cox regression
- Proportional hazards assumption assessment
- Stratified Cox regression

### 3.8 RBP Network

Explores functional associations between TARBP2 and selected proteins involved in RNA processing and RNA regulation.

Candidate proteins include:

- DICER1
- AGO2
- DROSHA
- DGCR8
- IGF2BP1
- ELAVL1

The network analysis uses STRING resources and NetworkX.

STRING functional associations do not necessarily represent direct physical protein–protein interactions.

### 3.9 Integrated Role Assessment

Combines multiple evidence categories:

- Pan-cancer expression
- Tumor–normal expression comparison
- Survival association
- Protein functional association network

This module provides an exploratory assessment of potential TARBP2-related cancer biology.

It is not intended to establish a definitive oncogenic or tumor-suppressive classification.

## 4. Data Sources

| Resource | Application |
|---|---|
| The Cancer Genome Atlas (TCGA) | Cancer expression and clinical data |
| UCSC Xena | Public cancer expression and clinical data resources |
| STRING | Protein functional association information |
| AlphaFold | Predicted protein structural information |

The repository contains processed datasets used by the application.

The original large TCGA expression matrix is excluded from the Git repository because of its size. It is used for offline data processing rather than being included as a required application file.

## 5. Selected Research Findings

The following results summarize the analyses performed during project development. They should be interpreted as exploratory findings from the analyzed public datasets.

### 5.1 Pan-Cancer Survival Analysis

Across 32 cancer types:

- KIRC was the only cancer type reported with a statistically significant Log-rank FDR below 0.05.
- KIRC was also the only cancer type reported with a statistically significant Cox FDR below 0.05.

This suggests that the observed association between TARBP2 expression and overall survival may differ across cancer contexts.

### 5.2 KIRC Survival Analysis

The KIRC cohort included:

| Characteristic | Value |
|---|---:|
| Patients | 531 |
| Death events | 175 |
| High-expression group | 264 |
| Low-expression group | 267 |
| Median TARBP2 expression | 8.200 |

**Kaplan–Meier analysis**

| Metric | Result |
|---|---:|
| Log-rank P-value | 2.5028 × 10⁻¹⁰ |
| Deaths in high-expression group | 124 |
| Deaths in low-expression group | 51 |

**Univariate Cox regression**

| Metric | Result |
|---|---:|
| Hazard ratio | 2.745 |
| 95% confidence interval | 1.981–3.803 |
| P-value | 1.3109 × 10⁻⁹ |

**Multivariable Cox regression**

The multivariable model included TARBP2 expression, age, gender, and tumor stage.

| Variable | HR | 95% CI | P-value |
|---|---:|---:|---:|
| High TARBP2 expression | 2.036 | 1.457–2.847 | 3.1830 × 10⁻⁵ |
| Age | 1.029 | 1.015–1.043 | 0.00004 |
| Gender | 1.030 | 0.750–1.414 | 0.8555 |
| Advanced stage | 3.223 | 2.332–4.455 | < 0.001 |

Complete cases included 528 patients.

**Stratified Cox regression**

A stratified Cox model was additionally performed using advanced tumor stage as a stratification variable.

| Metric | Result |
|---|---:|
| Patients | 528 |
| Death events | 174 |
| TARBP2 HR | 1.959 |
| 95% CI | 1.400–2.741 |
| P-value | 8.8182 × 10⁻⁵ |

The results indicate that higher TARBP2 expression was associated with poorer overall survival in the analyzed KIRC cohort, including after adjustment for selected clinical variables and in the stage-stratified model.

These findings do not establish causality or clinical prognostic utility.

### 5.3 LUAD Survival Analysis

The LUAD cohort showed no statistically significant association in the reported analysis.

| Metric | Result |
|---|---:|
| Patients | 502 |
| High-expression group | 250 |
| Low-expression group | 252 |
| Log-rank P-value | 0.5636 |
| Cox HR | 1.090 |
| 95% CI | 0.814–1.458 |
| Cox P-value | 0.5635 |

This contrast with KIRC highlights the importance of cancer-specific interpretation.

## 6. Statistical Methods

| Method | Purpose |
|---|---|
| Descriptive statistics | Summarize gene expression distributions |
| Wilcoxon signed-rank test | Compare paired tumor and normal samples |
| Mann–Whitney U test | Compare independent tumor and normal samples |
| Kaplan–Meier estimator | Estimate overall survival distributions |
| Log-rank test | Compare survival distributions |
| Univariate Cox regression | Evaluate individual associations with survival |
| Multivariable Cox regression | Adjust for selected clinical covariates |
| Stratified Cox regression | Allow different baseline hazards across strata |
| Benjamini–Hochberg FDR | Correct for multiple hypothesis testing |

## 7. Technology Stack

| Technology | Purpose |
|---|---|
| Python | Main programming language |
| Streamlit | Interactive web application |
| Pandas | Data processing |
| NumPy | Numerical computation |
| Matplotlib | Data visualization |
| SciPy | Statistical testing |
| Lifelines | Survival analysis |
| Scikit-learn | Machine learning utilities |
| NetworkX | Network analysis |
| Requests | External resource access |
| py3Dmol | Interactive molecular visualization |

## 8. Repository Structure

```text
TARBP2-Explorer/
│
├── app.py
├── README.md
├── requirements.txt
├── .gitignore
│
├── check_tcga.py
├── merge_tcga.py
│
├── data/
│   ├── TCGA/
│   │   ├── TARBP2_TCGA_all_samples.csv
│   │   ├── TARBP2_cancer_summary.csv
│   │   ├── TARBP2_metastatic.csv
│   │   ├── TARBP2_normal_tissue.csv
│   │   └── TARBP2_primary_tumor.csv
│   │
│   ├── clinical/
│   │   └── Survival_SupplementalTable_S1_20171025_xena_sp
│   │
│   └── structure/
│       └── TARBP2.pdb
│
├── images/
│   └── trbp2_structure.png
│
└── pages/
    ├── 1_TRBP2_RNAi_updated.py
    ├── 2_Protein_Structure_colored.py
    ├── 3_Cancer_Analysis.py
    ├── 4_RBP_Network.py
    ├── 4_Tumor_Normal_Analysis_Updated.py
    ├── 5_Survival_Analysis.py
    ├── 6_PanCancer_Survival.py
    ├── 7_KIRC_Deep_Dive.py
    └── Role_Assessment_Updated.py
```

## 9. Installation and Usage

### Requirements

- Python
- pip

The project dependencies are listed in `requirements.txt`.

### Clone the Repository

```bash
git clone https://github.com/joyful-0410/TARBP2-Explorer.git
cd TARBP2-Explorer
```

### Install Dependencies

```bash
pip install -r requirements.txt
```

### Run the Application

```bash
streamlit run app.py
```

The application will be available in your local browser.

**Note:** The repository includes processed datasets required by the application. The original large TCGA expression matrix is not included.

## 10. Limitations

Several limitations should be considered when interpreting the results:

1. **Observational data:** Associations identified from public datasets do not establish causal relationships.
2. **Clinical confounding:** Survival outcomes may be influenced by age, gender, tumor stage, and other clinical characteristics.
3. **Model assumptions:** Cox regression requires assessment of the proportional hazards assumption.
4. **Multiple comparisons:** Pan-cancer analyses require appropriate correction for multiple testing.
5. **Sample pairing:** Tumor–normal comparisons depend on sample availability and pairing information.
6. **Network interpretation:** STRING functional associations do not necessarily indicate direct physical interactions.
7. **Predicted protein structure:** Computationally predicted structures are not equivalent to experimentally determined structures.
8. **No experimental validation:** The findings require further experimental and independent clinical validation.

This platform is intended for research exploration and educational purposes. It is not designed for clinical diagnosis or treatment decisions.

## 11. Future Directions

Potential improvements include:

- Validation using independent cancer cohorts.
- Further investigation of clinical covariates and survival model assumptions.
- Integration of additional RNA-processing and RNA-binding protein resources.
- Improved visualization of cancer-specific expression patterns.
- Further exploration of TARBP2-associated molecular pathways.

## 12. Acknowledgements

This project uses publicly available biomedical resources and open-source software, including TCGA-related datasets, UCSC Xena, STRING, AlphaFold, Python, and Streamlit.

Users should consult the original database publications and resource documentation when reusing the underlying datasets.

## 13. References

1. TCGA Research Network. Comprehensive molecular portraits of human breast tumours. Nature. 2012;490:61–70. doi:10.1038/nature11412.

2. Goldman MJ, et al. Visualizing and interpreting cancer genomics data via the Xena platform. Nat Biotechnol. 2020;38:675–678. doi:10.1038/s41587-020-0546-8.

3. Szklarczyk D, et al. The STRING database in 2023: protein-protein association networks and functional enrichment analyses for any sequenced genome of interest. Nucleic Acids Res. 2023;51(D1):D638–D646. doi:10.1093/nar/gkac1000.

4. Jumper J, et al. Highly accurate protein structure prediction with AlphaFold. Nature. 2021;596:583–589. doi:10.1038/s41586-021-03819-2.

5. Varadi M, et al. AlphaFold Protein Structure Database in 2024: providing structure coverage for over 214 million protein sequences. Nucleic Acids Res. 2024;52(D1):D368–D375. doi:10.1093/nar/gkad1011.

6. Kaplan EL, Meier P. Nonparametric estimation from incomplete observations. J Am Stat Assoc. 1958;53(282):457–481. doi:10.1080/01621459.1958.10501452.

7. Cox DR. Regression models and life-tables. J R Stat Soc Series B. 1972;34(2):187–220. doi:10.1111/j.2517-6161.1972.tb00899.x.

8. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B. 1995;57(1):289–300. doi:10.1111/j.2517-6161.1995.tb02031.x.

9. Liu J, et al. An Integrated TCGA Pan-Cancer Clinical Data Resource to Drive High-Quality Survival Outcome Analytics. Cell. 2018;173(2):400–416.e11. doi:10.1016/j.cell.2018.02.052.

---

**Project:** TARBP2 Cancer Bioinformatics Platform  
**Research Focus:** Cancer Bioinformatics · Gene Expression · Survival Analysis · RNA-binding Proteins · Protein Structure  
**Development:** Python · Streamlit