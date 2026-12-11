This repository contains the image analysis pipelines, clinical data analysis scripts, and transcriptomic analysis scripts used in:


Eder I, Baghaei M, Maurya S, Yu V, Wilson E, Tuan S-Y, Kashkoush A, Liu J-J, Liu S, Luo J, Storkus WJ, Roy P. Profilin-1 Deficiency Activates STING to Drive T Cell-Mediated Anti-Tumor Immunity in Breast Cancer.

Correspondence: Partha Roy (par19@pitt.edu), Department of Bioengineering, University of Pittsburgh.


What is in this repository
1. Image Analysis - CellProfiler pipelines, Fiji macros, and R scripts. When R scripts are present in the image analysis folder, they are meant to be run on the outputs of the Cellprofiler pipeline or Fiji macro.
2. Clinical data analysis — R scripts used to analyze the TCGA Pan-Cancer Atlas cohort, including the multivariable regression of fraction genome altered (FGA) on PFN1 expression with adjustment for age, sex, tumor purity, and cancer type. The TCGA cohort analyzed in this study is available in the clinical data analysis folder.


These scripts and pipelines were written for the specific datasets in this study rather than as a general-purpose package. Paths at the top of each script may need to be edited for your environment. Figure-level cosmetic adjustments (panel assembly, label placement) were made outside of this code.

Funding:

Supported by NIH NCI F31-CA306130, NIBIB T32-EB001026, NCATS TL1-TR001858 (I.E.), NIH R01CA248873, R01CA271095, R21EY032632, and Department of Defense HT9425-24-1-0556 (P.R.).
