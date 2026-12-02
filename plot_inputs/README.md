# Bundled numerical estimates

These four tables contain model-level or gene-level values. They are small enough to check the main numerical results with a standard Python installation. Detailed source references and third-party terms are in [the attribution file](../THIRD_PARTY.md).

| File in `source_data/` | Unit | Reader use |
|---|---|---|
| `Fig3_two_pathways_all_members.tsv.gz` | One gene-set member and analysis block per row, including unavailable estimates | Draw Figure 3 and S12 and count positive, negative and uncertain estimates. |
| `fig45/Fig5_E_FUS_models.tsv` | One fibre class and protein model per row | Compare the primary, baseline-adjusted and wild-bootstrap results for FUS in final Figure 4. Percentage-scale effects are obtained from the models for log post-training strength. |
| `fig45/Fig4_D_model_intervals.tsv` | One unsigned RNA target set and model per row | Inspect measured/defined target counts and conditional slopes in percentage points for the eight-person composite strength endpoint in Figure 5. This extract omits the two columns listing target gene memberships. |
| `fig6/regulatory_all24_five_variants.tsv` | One reported donor-covariance relationship and model variant per row | Compare five estimates for each of 24 relationships in Figure 6 and S11. The `q_planned` field carries the correction from the full planned family. |

The original modelling code computes multiple-testing corrections over the respective complete families. Applying a new correction across the displayed rows would answer a different question. Standard input filenames retain their historical figure numbers for direct use with the plotting code.
