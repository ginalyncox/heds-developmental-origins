# Dataset feasibility — 2026-12-03

Sources inspected: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE218012 ; https://www.ncbi.nlm.nih.gov/bioproject/901920 ; https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6732775 ; https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6732679 ; https://pmc.ncbi.nlm.nih.gov/articles/PMC9777098/ ; https://doi.org/10.1371/journal.pgen.1011902 .

Human GEO series confirms 80 donors and 200 sample records, with replicate labels. Full donor-to-sample mapping not yet inspected. CHP processed values are normalized RPM; raw reads available via SRA (BioProject PRJNA901920). GEO lists a 24.9 MB CHP archive and transcript annotation CSV. BioProject reports about 0.13 TB of sequence data. No downloads or checksums yet. For normalized expression consider donor-level summaries or replicate-aware limma after inspecting scale, distributions and replicate type; for raw counts use appropriate count models only after valid quantification. Avoid unequal donor weighting and pseudoreplication.

Mouse accession is confirmed by Dingwall et al. data availability statement; direct full GEO metadata not yet obtained. Separate RNA and ATAC assays, verify stages, genotype and pooling before choosing contrasts. Restrict primary developmental analysis to verified normal controls. Do not pool species or compare raw expression magnitudes.

Feasibility: conditional for exploratory pathway overlap, not a test of prenatal causation. Acquisition gate remains open: complete sample metadata, donor mapping, count formats, reuse terms and checksums outstanding. No analysis or results. Earlier source verification assertions outside these records remain provisional.
