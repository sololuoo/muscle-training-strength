"""English labels, source mappings and statistical notes for the seven supplementary workbooks."""
TITLES = {
    1: ("Study design, clinical outcomes and sources", "Study_design"),
    2: ("Cell identities and RNA responses to training", "Atlas_and_training"),
    3: ("Training-responsive gene-set members and strength", "Member_evidence"),
    4: ("Fiber protein responses and strength associations", "Fiber_proteomics"),
    5: ("RNA strength screens and target-set responses", "RNA_strength"),
    6: ("Spatial expression and donor-level regulatory associations", "Spatial_and_regulatory"),
    7: ("Complete results and archive inventory", "Complete_results")
}

STUDIES = [
 ("E-MTAB-15009","Single-nucleus RNA","Within-donor comparison of the trained and contralateral legs after two weeks of interval training",18,"10 control participants and 8 with type 2 diabetes; 36 muscle samples","Cell identities, cell-specific training responses and regulatory associations"),
 ("GSE157585","Bulk RNA","Paired biopsies from the MASTERS placebo training arm",24,"One training study","Whole-muscle training response"),
 ("GSE97084","Bulk RNA","Paired biopsies from the resistance-training arm",18,"One training study","Whole-muscle training response"),
 ("GSE117525","Expression microarray","Paired biopsies from the placebo groups of two resistance-training protocols",32,"18 healthy older adults trained three times weekly; 14 (pre-)frail adults trained twice weekly. Both protocols share this GEO accession.","Whole-muscle training response in each stratum"),
 ("GSE137832","Targeted RNA (Ion AmpliSeq)","12-week longitudinal study of endurance, resistance or concurrent training",18,"Men; six per arm","Association of RNA change with post-training leg-press strength"),
 ("GSE184951","Bulk RNA","Longitudinal aerobic training in myotonic dystrophy type 1 (DM1)",11,"Donors with matched RNA and knee-extension torque","Association of RNA change with post-training torque"),
 ("GSE208639","Bulk RNA","Longitudinal resistance training in men with DM1",8,"Paired RNA and a four-exercise strength outcome","Association of RNA change with composite strength change"),
 ("GSE167186","Bulk RNA","Cross-sectional analysis of older men","51 per endpoint","Each endpoint n=51, 49 shared; 53 unique across the two endpoints.","Association of RNA levels with leg-press or grip strength"),
 ("PXD056664","Fiber proteomics","Eight weeks of resistance training with pre- and post-training type I and II fiber pools",23,"12 men and 11 women; fiber types share participants","Training effects, direct fiber comparison and association with leg-press strength"),
 ("GSE270703","Visium and immunofluorescence","Paired biopsies before and after training",5,"10 sections and 7,674 tissue spots","Donor-paired spatial expression")
]

CLINICAL = [
 ("GSE137832","Leg-press one-repetition maximum (1RM)",18,"Longitudinal","Conditional post-training log strength","Baseline log strength and training arm","Relative difference (%) per SD of molecular change","Zhao et al., Supplementary Table S2, columns for pre- and post-training leg press. Individual S2 columns omit units; the article reports group summaries in kg (Tables 1 and 2). This analysis reports relative differences.","https://doi.org/10.1371/journal.pone.0340309.s002"),
 ("GSE184951","Right knee-extension torque",11,"Longitudinal","Conditional post-training log torque (original unit, Nm)","Baseline log torque","Relative difference (%) per SD of molecular change","Mikhail et al., Source Data, Sheet1 columns AG and AH. Maximal isometric torque at 90 degrees on a Biodex System 3.","https://www.jci.org/articles/view/156125"),
 ("GSE208639","Composite four-exercise 1RM change",8,"Longitudinal","Mean percentage change across four exercises","Intercept","Percentage points per SD of molecular change","Davey et al., Figure 3E source data. Components include measured or estimated 1RM values.","https://insight.jci.org/articles/view/163856"),
 ("GSE167186","Bilateral leg-press 1RM (kg)",51,"Cross-sectional","Log strength level","Age","Relative difference (%) per SD of molecular level","GEO sample metadata, leg press (kg), Cybex Eagle bilateral leg press.","https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE167186"),
 ("GSE167186","Grip strength (kg)",51,"Cross-sectional","Log strength level","Age","Relative difference (%) per SD of molecular level","GEO sample metadata, grip strength (kg). This outcome shares 49 donors with leg press.","https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE167186"),
 ("PXD056664","Leg-press 1RM",23,"Longitudinal","Conditional post-training log strength","Baseline log strength and sex","Relative difference (%) per SD of protein change","Moesgaard et al., participant metadata and paired fiber proteomics. Effective n varies by protein and fiber; each FUS model uses 22 pairs.","https://github.com/fpm-cbmr/REX_sex_fibertype_proteomics")
]

RESOURCES = [
 ("ArrayExpress / BioStudies","Original nuclear dataset","Hansen et al. Cell identities and within-donor terminal leg contrast.","https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-15009"),
 ("PRIDE","Original proteomics dataset","Moesgaard et al. Original files; processed matrices are processing variants of the same cohort.","https://www.ebi.ac.uk/pride/archive/projects/PXD056664"),
 ("Author repository","Processed fiber proteomics","Moesgaard et al. Retain the authors' citation and repository terms.","https://github.com/fpm-cbmr/REX_sex_fibertype_proteomics"),
 ("GSE137832 source record","Original investigator record","Shamim. Study record linked by GEO; paired physiological measurements used here are in Zhao et al. Table S2.","https://doi.org/10.26199/acu.8vywq"),
 ("MSigDB 2025.1.Hs","Hallmark, Reactome and GO Biological Process","Broad Institute, MIT and Regents of the University of California. Cite MSigDB, Liberzon et al. and the original gene-set sources. This release links original gene-set identifiers to analysis estimates.","https://docs.gsea-msigdb.org/MSigDB/Release_Notes/MSigDB_2025.1.Hs/"),
 ("MSigDB license","Use and redistribution","MSigDB uses CC BY 4.0 with additional terms for specified source collections. Retain source attribution and consult collection-specific terms.","https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp"),
 ("Reactome","Pathway source","Credit Reactome and the original pathway curators when reusing Reactome annotations.","https://reactome.org/license"),
 ("Gene Ontology Consortium","Gene Ontology Biological Process","Credit the Gene Ontology Consortium and the source annotation providers.","https://geneontology.org/docs/go-citation-policy/"),
 ("CollecTRI","Transcription factor–target resource","Müller-Dott et al. Original resource and contributing databases retain their own terms.","https://doi.org/10.1093/nar/gkad841"),
 ("LIANA","Cell–cell communication resources","Dimitrov et al. Cite original interaction resources when redistributing underlying annotations.","https://doi.org/10.1038/s41467-022-30755-0"),
 ("Spatial transcriptomics","Study publication","Stec et al. The donor is the unit of inference for training, and spots are spatial observations.","https://doi.org/10.1016/j.isci.2025.113301"),
]

STATS = [
 ("Analysis unit","Individual participant or donor","Nuclei, spots, fibers, time points and molecular features can share a donor."),
 ("Effect","Original fitted effect in the named model","Training expression effects are log2 fold changes. Log-strength slopes can also be displayed as 100 × [exp(beta) − 1]."),
 ("Composite strength change","Percentage points per SD of RNA change","GSE208639 uses the original arithmetic mean of the four task-specific percent changes."),
 ("HC3 and 95% CI","Heteroskedasticity-consistent type 3 standard errors and pointwise t intervals","Use the residual degrees of freedom for the individual model."),
 ("BH / q / FDR","Benjamini–Hochberg adjusted P value","Interpret within the named endpoint, layer, fiber, direction or library family. The joint and estimable-only fields have separate denominators."),
 ("CAMERA","Competitive gene-set test accounting for inter-gene correlation","Estimated residual correlation and fixed 0.01 and 0.05 settings appear separately."),
 ("Donor mean","Mean expression change among measured set members for each donor","Inference uses biological pairs within the named study or nuclear class."),
 ("delta / SD","Longitudinal: post minus pre. E-MTAB-15009: terminal trained minus contralateral leg. SD is the model-specific sample SD.","A conditional strength effect is expressed per one SD of molecular change."),
 ("LOO","Leave-one-donor-out estimate","A sensitivity check on influence. Signs and limits use the original model scale."),
 ("Wild bootstrap","Resampling-based P or BH value","Columns retain the original number of attempted and valid draws, family and numerical resolution."),
 ("NA / blank","Unavailable, inapplicable or unestimated, as indicated by source status","Zero is a measured or estimated numeric value. See coverage and status fields."),
 ("Unsigned target response","Expression summary of genes attributed to a source TF","The score describes target RNA without using biochemical TF activity or signed activity weights."),
 ("Positive in both","Positive log2 fold-change estimates in both focal training studies","Within-subset sign counts and endpoint-specific CI denominators are given in Table 3."),
 ("Study design","Result-informed exploratory reuse of public data","Technical variants and shared parent studies do not contribute independent cohorts.")
]

# A worksheet title, a member path inside Figure_source_tables.tar.gz, and its interpretation.
SHEETS = {
2: [
 ("Nucleus counts","atlas/atlas_Fig1_nucleus_counts.tsv","All retained nuclei, grouped by cell identity."),
 ("Donor pair coverage","fig12/Fig1_pair_coverage.tsv","A pair requires both legs for the donor and named cell class."),
 ("Identity markers","fig12/Fig1_marker_summary.tsv","Detected fractions and mean normalized expression for identity markers."),
 ("Atlas labels","fig12/Fig1_label_anchors.tsv","Frozen embedding coordinates assigned to the atlas labels."),
 ("Donor composition","atlas/composition_all_retained.tsv","Nuclear composition by sample, leg and donor."),
 ("Paired fractions","atlas/atlas_Fig1_paired_fraction_difference.tsv","Paired changes in the fractions of retained cell classes."),
 ("Rank coverage","fig12/Fig2_rank_coverage.tsv","Whole-transcriptome rank denominators and measured members in the two focal pathways."),
 ("Donor means","fig12/Fig2_donor_mean.tsv","Paired mean changes with original pointwise intervals and Hallmark-family multiplicity estimates."),
 ("CAMERA scenarios","fig12/Fig2_CAMERA_scenarios.tsv","Competitive enrichment for two pathways at each original correlation setting."),
 ("Cell class BH counts","fig12/Fig2_nonmyonuclear_BH_counts.tsv","Counts passing BH 0.05 in five nonmyonuclear classes across libraries."),
 ("Pathway coverage","fig12/atlas_pathway_completion_summary.tsv","Coverage of the full pathway analysis by cell class and library.")],
3: [
 ("Reviewed denominators","reviewed/Fig3_denominator_counts.tsv","Within each two-study-positive subset, compare positive, negative, unavailable and pointwise interval counts."),
 ("All 400 memberships","Fig3_two_pathways_all_members.tsv.gz","All 200 members per focal pathway across 16 blocks; signs, intervals and unavailable results retain original model status."),
 ("Member summaries","Fig3_member_summary.tsv","Counts and available confidence intervals across all defined members of each set."),
 ("Sign combinations","Fig3_same_gene_signs.tsv","All observed direction combinations and their denominators."),
 ("Illustrated genes","Fig3_named_members_original_models.tsv","FN1, CD44 and NDUFS2 across all original analysis blocks."),
 ("Atlas pages","Fig3_page_index.tsv","Page number for each of the 400 focal memberships.")],
4: [
 ("Fiber strength models","fig45/Fig5_A_strength_both_fibres.tsv","Complete expanded-layer protein entry list, retaining model-specific availability."),
 ("Mean change and strength","fig45/Fig5_B_mean_and_strength_type_II.tsv","Type II training changes and conditional strength models with their separate tests."),
 ("FUS observed abundance","fig45/protein_FUS_all_paired_values.tsv","Both time points and single-time-point observations for all available donors."),
 ("FUS complete pairs","fig45/Fig5_C_FUS_paired.tsv","Complete paired log2 protein abundance and the within-donor change."),
 ("FUS training intervals","fig45/Fig5_C_FUS_mean_intervals.tsv","Model estimates for fiber-specific training changes and the paired fiber contrast."),
 ("FUS adjusted coordinates","fig45/Fig5_D_FUS_partial.tsv","Type II partial-regression coordinates adjusted for baseline strength and sex."),
 ("FUS model sensitivity","fig45/Fig5_E_FUS_models.tsv","Primary and baseline-protein-adjusted models with HC3 intervals and multiplicity estimates."),
 ("FUS donor influence","fig45/Fig5_F_FUS_leave_one.tsv","Leave-one-donor-out estimates in the original scale and percent scale.")],
5: [
 ("Screen sizes","fig45/Fig4_A_scope.tsv","All primary screen families by molecular layer and strength endpoint."),
 ("Technical scenarios","fig45/Fig4_technical_expression_scenarios.tsv","Declared and estimable objects and BH discoveries across expression scenarios."),
 ("RNA examples","fig45/rna_display_objects_all_cohorts.tsv","Original estimates across cohorts for displayed objects, with status, coverage and multiplicity fields."),
 ("Targets across cohorts","fig45/Fig4_B_across_cohorts.tsv","Unsigned MTF1 and TFAM target-response associations across endpoints."),
 ("Donor coordinates","fig45/Fig4_C_donor_coordinates.tsv","Participant-level adjusted coordinates in the eight-donor longitudinal study."),
 ("Model intervals","fig45/Fig4_D_model_intervals.tsv","Primary and baseline-RNA-adjusted target-response estimates and pointwise 95% CIs."),
 ("Target expression","fig45/Fig4_E_log2_expression_changes.tsv","Gene-level paired log2 CPM changes for measured targets of the two resources."),
 ("Target sensitivities","fig45/Fig4_existing_target_sensitivities.tsv","All archived sensitivity settings for the two illustrated targets.")],
6: [
 ("Spatial donor means","fig6/spatial_donor_descriptive_means.tsv","Descriptive sample means and medians by donor, condition, feature and region."),
 ("Spatial models","fig6/spatial_existing_gene_model_results.tsv","Paired model estimates, gene-family multiplicity and sensitivity scenarios."),
 ("Spatial family sizes","fig6/spatial_existing_gene_family_sizes.tsv","Number of tested genes by scenario."),
 ("Slides and coordinates","fig6/spatial_slides_and_coordinate_bounds.tsv","Dimensions, spot scaling and coordinate bounds for all ten sections."),
 ("Feature scales","fig6/spatial_feature_coverage_and_scales.tsv","Measured genes, spatial expression scales and display limits."),
 ("Spot expression","fig6/spatial_spot_plot_sources.tsv","Coordinates, RNA expression and QC status for each of the 7,674 spots."),
 ("All 24 relations","fig6/regulatory_all24_relations_unchanged.tsv","The 24 retained primary relations with donor counts, pointwise intervals and original correction families."),
 ("Relation sensitivities","fig6/regulatory_all24_five_variants.tsv","Five model variants for each of the 24 retained relations."),
 ("Donor coordinates","fig6/regulatory_illustrative_donor_coordinates.tsv","Donor-level paired changes for illustrated relations."),
 ("Network edges","fig6/regulatory_network_edges.tsv","Sender, receiver, ligand, receptor, target response and adjusted association."),
 ("Grouped directions","fig6/Fig6B_grouped_edges.tsv","Number of retained associations by sender, receiver and sign.")]
}
