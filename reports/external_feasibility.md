# External Validation Feasibility

## GSE13213
- Samples: 117
- Platform(s): ['GPL6480'] (same as primary: False)
- Metadata columns: ['annotation', 'cohort', 'age', 'sex', 'histology', 'smoking_(bi)', 'tnm_(pathological)', 'stage_(pathological_)', 'status', 'survival_(days)', 'evidence_of_relapse', 'site_of_relapse', 'egfr_status', 'k-ras_status', 'p53_status']
- EGFR-related columns: ['egfr_status']
- EGFR mutant / wild-type (combined parse): 45 / 72
- Histology: {'AD': 117}
  - `egfr_status`: parsed {'mutant': 45, 'wildtype': 72, 'unresolved': 0}; raw values: {'Wt': 72, 'Mut': 45}
- **Usable for validation (auto-check only): True**

## GSE11969
- Samples: 163
- Platform(s): ['GPL7015'] (same as primary: False)
- Metadata columns: ['annotation', 'position_in_figure_1_(l_to_r)', 'age', 'sex', 'histology', 'smoking_(bi)', 'ptnm', 'pstage', 'status', 'survival_(days)', 'evidence_of_relapse', 'site_of_relapse', 'egfr_status', 'k-ras_status', 'p53_status', 'gefitinib_treatment', 'position_in_figure_2_(l_to_r)', 'expression_profile-based_classification', 'invasion', 'necrosis', 'grade', 'bac_features']
- EGFR-related columns: ['egfr_status']
- EGFR mutant / wild-type (combined parse): 34 / 115
- Histology: {'AD': 90, 'SQ': 35, 'LA': 18, 'SCLC': 9, 'Normal lung tissue': 5, 'AS': 4, 'LCNEC': 2}
  - `egfr_status`: parsed {'mutant': 34, 'wildtype': 115, 'unresolved': 14}; raw values: {'Wt': 115, 'Mut': 34, 'NA': 14}
- **Usable for validation (auto-check only): True**

## GSE31852
- Samples: 124
- Platform(s): ['GPL6244'] (same as primary: False)
- Metadata columns: ['egfr_mutation', 'raw_char_4', 'raw_char_5', 'raw_char_6', 'raw_char_7', 'raw_char_8', 'raw_char_9', 'raw_char_10', 'raw_char_11', 'raw_char_12', 'raw_char_13', 'raw_char_14', 'raw_char_15', 'raw_char_16', 'raw_char_17', 'raw_char_18', 'raw_char_19', 'raw_char_20', 'raw_char_21', 'treatment', 'markergroup', '8-week_disease_control_(1=yes,_0=no)', 'randomization_date', 'date_of_progression', 'pfsc_(1=progressed;_0=not_progressed)', 'pfsm_(month)']
- EGFR-related columns: ['egfr_mutation', 'raw_char_4', 'raw_char_5', 'raw_char_6', 'raw_char_7', 'raw_char_8', 'raw_char_9']
- EGFR mutant / wild-type (combined parse): 20 / 104
- Histology: n/a
  - `egfr_mutation`: parsed {'mutant': 20, 'wildtype': 104, 'unresolved': 0}; raw values: {'WT': 104, 'Mutant': 20}
  - `raw_char_4`: parsed {'mutant': 20, 'wildtype': 0, 'unresolved': 104}; raw values: {'kras mutation: WT': 83, 'kras mutation: Mutant': 21, 'egfr activating mutation: Yes': 11, 'egfr activating mutation: Unknown': 6, 'egfr activating mutation: unknown': 3}
  - `raw_char_5`: parsed {'mutant': 16, 'wildtype': 0, 'unresolved': 108}; raw values: {'egfr mutation exon: Exon 20': 5, 'egfr mutation exon: Exon 21': 4, 'concomitant t790m: Yes': 4, 'egfr mutation exon: Exon 19': 4, 'egfr index: 0.63': 3, 'egfr index: 0.21': 2, 'egfr index: 0.87': 2, 'egfr index: 1.05': 2, 'egfr index: 0.86': 2, 'egfr index: 0.35': 2, 'egfr index: 0.26': 2, 'egfr index: 1.17': 2}
  - `raw_char_6`: parsed {'mutant': 20, 'wildtype': 0, 'unresolved': 104}; raw values: {'': 34, 'treatment: erlotinib': 25, 'histology-iw revised: Adenocarcinoma': 24, 'disease: non small cell lung cancer': 8, 'histology-iw revised: NSCLC': 7, 'histology-iw revised: Squamous Cell Carcinoma': 5, 'egfr mutation pattern: del746-750': 4, 'egfr mutation exon: Exon 19/Exon 20': 3, 'egfr mutation pattern: AAA860ATA': 2, 'egfr mutation pattern: GAC800TAC': 1, 'egfr mutation pattern: ACA854ATA': 1, 'histology-iw revised: Adenosquamous': 1}
  - `raw_char_7`: parsed {'mutant': 4, 'wildtype': 37, 'unresolved': 83}; raw values: {'egfr-iw type: No': 37, '': 34, 'kras mutation: WT': 13, 'kras_mut_iw: Yes': 8, 'kras mutation: Mutant': 3, 'randomization date: 2008-01-31': 3, 'egfr mutation pattern: del746-750/ACG790ATG': 2, 'randomization date: 9/27/2007': 1, 'randomization date: 4/17/2008': 1, 'randomization date: 7/24/2008': 1, 'randomization date: 8/25/2008': 1, 'randomization date: 2008-02-01': 1}
  - `raw_char_8`: parsed {'mutant': 0, 'wildtype': 0, 'unresolved': 124}; raw values: {'': 34, 'kras-iw mutation  (yes/no): No': 30, 'kras-iw mutation  (yes/no): Yes': 7, 'kras_mut_codon: 12': 7, 'kras mutation: WT': 4, 'date of progression: 2008-05-05': 2, 'date of progression: 2009-10-13': 2, 'date of progression: 1/4/2008': 1, 'egfr index: 1.25': 1, 'date of progression: 6/18/2008': 1, 'egfr index: 1.09': 1, 'kras_mut_codon: 61': 1}
  - `raw_char_9`: parsed {'mutant': 0, 'wildtype': 0, 'unresolved': 124}; raw values: {'': 47, 'progression-free survival status: 1': 25, 'gender: Male': 16, 'gender: Female': 14, 'codon kras mut: 12': 7, 'disease: non small cell lung cancer': 3, 'kras_mut_type: GGT12GCT': 2, 'kras_mut_type: GGT12TGT': 1, 'kras_mut_type: CAA61CAC': 1, 'kras_mut_type: GGT12GAT': 1, 'kras_mut_type: GGT12GTT,GGC13TGC': 1, 'kras_mut_type: GGT12CGT': 1}
- **Usable for validation (auto-check only): True**

## GSE72094
- Samples: 442
- Platform(s): ['GPL15048'] (same as primary: False)
- Metadata columns: ['barcode_microarray', 'filename_microarray', 'rna_barin', 'patient_id', 'gender', 'age_at_diagnosis', 'race', 'spanish_hispanic', 'smoking_status', 'vital_status', 'survival_time_in_days', 'stage', 'kras_status', 'egfr_status', 'stk11_status', 'tp53_status', 'raw_char_19', 'raw_char_20', 'raw_char_21']
- EGFR-related columns: ['egfr_status', 'raw_char_19']
- EGFR mutant / wild-type (combined parse): 47 / 395
- Histology: n/a
  - `egfr_status`: parsed {'mutant': 47, 'wildtype': 395, 'unresolved': 0}; raw values: {'WT': 395, 'Mut': 47}
  - `raw_char_19`: parsed {'mutant': 3, 'wildtype': 0, 'unresolved': 439}; raw values: {'': 154, 'kras_aa_mut: G12GC': 58, 'kras_aa_mut: G12GV': 31, 'kras_aa_mut: G12GD': 26, 'egfr_aa_mut: L858LR': 23, 'egfr_aa_mut: delE746-A750': 12, 'kras_aa_mut: G12GA': 8, 'kras_aa_mut: G13GD': 7, 'tp53_aa_mut: SpliceSite': 5, 'kras_aa_mut: G13GC': 5, 'stk11_aa_mut: SpliceSite': 4, 'tp53_aa_mut: E180*': 3}
- **Usable for validation (auto-check only): True**

Note: cohorts without a parsed EGFR label may still have it in supplementary files or the paper. Check manually before discarding. Also consider TCGA-LUAD.
