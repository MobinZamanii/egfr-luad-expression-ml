# External cohort build (QC only: no model, no performance)

## GSE13213
- gse: GSE13213
- n_series_samples: 117
- n_probes: 41000
- n_luad: 117
- n_label_unresolved_among_luad: 0
- scale: as is (range [-6.64, 12.47] has negatives: log-ratio-like)
- mapping: symbols from GPL6480.annot.gz
- map_probes_in_annotation: 41108
- map_unmapped: 10385
- map_multi_gene_dropped: 44
- map_probes_kept: 30679
- map_genes: 19529
- n_genes: 19529
- n_samples_used: 117
- EGFR_probe_chosen: A_23_P215790
- label_counts: {0: 72, 1: 45}
- kras_counts: {0.0: 102, 1.0: 15}
- egfr_x_kras_mutant_both: 0
- genes_shared_with_dev: 18002
- frac_dev_genes_present: 0.863

## GSE72094
- gse: GSE72094
- n_series_samples: 442
- n_probes: 60607
- n_luad: 442
- n_label_unresolved_among_luad: 0
- scale: as is (range [-0.31, 15.00] has negatives: log-ratio-like)
- mapping: symbols from GPL15048_family.soft.gz
- map_probes_in_annotation: 60607
- map_unmapped: 19583
- map_multi_gene_dropped: 0
- map_probes_kept: 41024
- map_genes: 22115
- n_genes: 22115
- n_samples_used: 442
- EGFR_probe_chosen: merck-BC070081_a_at
- label_counts: {0: 395, 1: 47}
- kras_counts: {0.0: 288, 1.0: 154}
- egfr_x_kras_mutant_both: 0
- genes_shared_with_dev: 16975
- frac_dev_genes_present: 0.814

## Gene intersection (development cohort and all external cohorts that built)
- 16072 genes -> data/metadata/gene_intersection.csv

