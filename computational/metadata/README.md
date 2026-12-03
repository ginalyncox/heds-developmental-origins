# Metadata review gate
2026-12-03: direct GEO retrieval attempted for both candidate accessions. GSE218012 returned a browser challenge; GSE272888 was inaccessible. No sample-level metadata was acquired this turn. Earlier reported counts and file formats remain provisional until independently reconciled.

Run scripts/acquire_metadata.R from the repository root in an internet-enabled R environment with GEOquery and Biobase installed. The script has not been executed or tested against these records. It exports series-matrix metadata, not raw reads or verified count matrices. If unavailable, retrieve SOFT metadata manually from GEO and document provenance.

Create a reviewed mapping with columns: accession, sample_accession, donor_or_animal_id, species, tissue, assay, clinical_group, developmental_stage, genotype, replicate_type, batch, inclusion, exclusion_reason, source_field. Preserve original labels and record unknowns explicitly. Do not infer donor identity from sample order. Verify pooling, technical versus biological replicates, covariates, assay and platform separately. Resolve ambiguities against publication and supplementary records before analysis.

For processed expression acquisition, first confirm exact supplementary filenames and formats from GEO; download only verified files, record source URL, retrieval timestamp, byte size and SHA-256, and inspect expression units and annotation. Do not treat normalized RPM as raw counts. Check reuse terms. No expression analysis until mapping and data integrity gates pass.
