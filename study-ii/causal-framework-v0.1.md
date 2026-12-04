# Study II — causal framework v0.1
2026-12-03 | Proposed, not frozen or authorized for analysis.
Basis: repository literature/alspac-birth-cohort-feasibility.md, reopened today. Its source assertions are provisional pending independent checks; exact variables and linked counts unknown. ALSPAC inquiry sent separately. No individual data accessed.

## Target question
Association of specific prenatal exposures with offspring joint hypermobility at adolescence. Candidate first exposure: documented breech presentation or oligohydramnios, analyzed separately, not a composite. These are proxies for prenatal mechanical conditions, not randomized interventions. Beighton score at age 14 candidate primary outcome; age 18 secondary longitudinal outcome subject to feasibility. No diagnosis of hEDS/HSD inferred. No causal effect claimed without defensible identification.

## Candidate DAG (arrows are assumptions, not findings)
```mermaid
graph TD
 F[Familial susceptibility] --> M[Maternal phenotype]
 F --> G[Offspring inherited susceptibility]
 M --> E[Prenatal mechanical condition]
 M --> Y[Adolescent hypermobility]
 G --> E
 G --> D[Fetal connective tissue development]
 C[Pre-exposure maternal and social factors] --> E
 C --> Y
 E --> D
 D --> Y
 E --> P[Gestational duration or delivery outcomes]
 P --> Y
 A[Offspring sex and age-related development] --> Y
 A --> E
 C --> S[Observed follow-up]
 Y --> S
 E --> S
```
A is shorthand: fetal sex may precede exposure; age at assessment and puberty do not cause prenatal exposure and must be separated in the operational DAG. M to Y represents other maternal pathways. G to E captures possible fetal susceptibility causing presentation or membrane/volume abnormalities; reverse-direction biological explanation rather than future outcome causing past exposure. S is selection, not a confounder.

## Adjustment strategy
Construct separate time-indexed DAGs for each exposure. Candidate pre-exposure covariates: maternal age, parity, socioeconomic circumstances, maternal phenotype, parental phenotype/genotype where available, fetal sex, pre-existing maternal disease. Exposure-specific common causes such as uterine anomalies, fetal anomalies or membrane rupture before ascertainment require timing and clinical justification. Do not claim this is a sufficient adjustment set: inherited susceptibility may be unmeasured. Do not automatically adjust for gestational age at birth, delivery mode, birthweight, fetal development, puberty or postnatal symptoms; some may be mediators/colliders. Age at assessment and measurement protocol are outcome measurement considerations. Avoid controlling for downstream variables when estimating total associations. Separate direct-effect questions require additional assumptions.

## Bias and analysis planning
Selection into live birth, attendance and complete-case linkage may bias estimates. Describe eligible population and attrition; compare observed vs missing where possible; assess positivity and sparse exposure cells; consider multiple imputation and inverse-probability weighting only with justified assumptions, diagnostics and adequate sample size. Account for siblings/repeated assessments and exposure misclassification. Prespecify outcome scale and thresholds after instrument verification but before outcome modeling. Report adjusted associations with uncertainty, not causal proof. Sensitivity analyses for unmeasured familial confounding and missingness; no post hoc exposure fishing. Maternal infection, medication and paternal exposures require separate DAGs and protocols. No parental blame or individual prediction.

## Gates
1. Confirm access eligibility, fees, ethics and institutional arrangements.
2. Obtain exact variable identifiers, timing, measurement definitions, linked counts and missingness; confirm prior studies.
3. Refine exposure-specific DAGs with clinical and epidemiological collaborators; identify estimand and feasible covariates.
4. Assess precision and feasibility using permitted aggregate counts; freeze separate SAP before outcome analysis.
5. Obtain explicit authorization and approved secure access before individual-level analysis.
All gates pending. Existing Study I frozen SAP unchanged. Study III recruitment remains closed. No new source verification or empirical analysis performed in this step.
