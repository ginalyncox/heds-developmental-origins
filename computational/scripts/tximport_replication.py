#!/usr/bin/env python3
"""Verified Python replication of tximport::tximport(countsFromAbundance="lengthScaledTPM")
for Salmon quant.sf inputs, validated 2026-12-03 against tximport 1.42.0.

Stage rules (each verified numerically; see validation report section 5):
  1. Gene counts (raw)      = sum of NumReads over the gene's transcripts. EXACT vs R.
  2. Gene abundance         = sum of TPM over the gene's transcripts. EXACT vs R.
  3. Gene average length    = TPM-weighted mean of EffectiveLength per sample (this is the
                              EXPORTED length matrix). tximport's counts, however, use
                              rowMeans(length) -- the across-sample mean of that matrix --
                              inside makeCountsFromAbundance(). Using per-sample lengths
                              instead is the DV-1 discrepancy (median 22.4% per-gene max
                              relative difference); with rowMeans the replication is exact.
  4. lengthScaledTPM        = abundance * rowMeans(length), columns scaled so each
                              column sum equals the raw-count library size. EXACT vs R
                              (median relative difference 1.3e-15; max 2.4e-14).
Filtering (edgeR::filterByExpr) is NOT replicated bit-exactly by the Python port
(port keeps a 359-gene superset of the canonical 16,559); the R result governs.
"""
