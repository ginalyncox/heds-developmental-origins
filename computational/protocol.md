# Exploratory computational research protocol
Draft 0.1 — 2026-12-03. Proposed, not preregistered; no data analyzed.

## Question
Are human hEDS/HSD-associated transcriptional changes enriched in pathways involved in mouse tendon maturation? This is a cross-species, cross-tissue exploratory comparison, not a test of prenatal causation.

## Acquisition gate
Candidate accessions GSE218012 and GSE272888. Direct GEO retrieval failed on this date (browser challenge and inaccessible record respectively). Confirm accession, publication, organism, tissue, age, sample counts, assay, donor identifiers, group definitions, raw counts and reuse terms before proceeding. Record URLs, retrieval date, checksums and metadata in a manifest. Do not rely on earlier unverified source assertions. Stop if accessions do not match.

## Analysis plan
1. Freeze sample inclusion and exclusion rules before inspecting contrasts. Use independent donors/animals as units; account for repeated samples and batches where estimable. Check library sizes, missingness, PCA, group/batch confounding and outliers. No outcome-driven exclusions.
2. For verified raw RNA-seq counts use DESeq2 or edgeR with design based on available covariates. If only normalized data exist, select a compatible method and document deviation. Compare hEDS versus controls, HSD versus controls and hEDS versus HSD separately. A combined contrast is secondary. Non-significance does not establish equivalence.
3. Analyze mouse RNA-seq developmental stages with a stage factor and prespecified contrasts after metadata inspection; analyze ATAC-seq separately if available. Do not pool human and mouse expression matrices.
4. Map one-to-one orthologs using a versioned Ensembl release; report unmapped genes. Define universe as expressed, tested, mappable genes in both datasets. Use ranked enrichment within each dataset and compare pathway results; test overlap with an appropriate null accounting for gene-set size and expression/detectability. Report effect sizes and BH-adjusted p-values, exploratory FDR 0.05. Use permutation where exchangeability permits; otherwise disclose limitations.
5. Prespecified candidate pathways: ECM organization, collagen maturation, TGF-beta, Hippo, inflammatory signaling, tendon differentiation. Candidate genes SCX, MKX, TNMD, LOX, KLK15, YAP1, COL1A1, COL3A1, PLOD1–3 and MMPs; confirm orthology and detectability. Candidate selection is literature-informed, not independent validation.
6. Sensitivity: alternate orthology filters, pathway databases, covariates, separate clinical groups, leave-one-donor-out if feasible, and comparison against unrelated tissue-development pathways. Report negative findings and uncertainty.
7. Record code, package versions, random seeds, metadata, exclusion log, contrasts, all tested pathways and outputs. No individual reidentification. Check data terms and applicable institutional/ethics requirements before dissemination.

## Interpretation
Shared pathways may reflect generic ECM biology, culture conditions, cell composition, injury or disease consequences. Mouse postnatal tendon is not human prenatal ligament; dermal fibroblasts are not tendon. Neither candidate dataset is established here to contain prenatal exposure measurements. No causal inference, diagnostic biomarker claim or treatment recommendation. Independent human replication and longitudinal exposure-linked functional studies are needed.

## Deliverables
Verified dataset manifest; frozen statistical analysis plan; reproducible scripts and environment; QC report; full results including null findings; separate exploratory report. Main hypothesis manuscripts unchanged until evidence and citations are verified.
