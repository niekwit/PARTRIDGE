# After the workflow

The workflow pre-screens the candidates, but the validation of novel insertions is manual.

1. **Check the strain background.** Look at `plots/snp_blocks.pdf` and
   `strain_segments/tables/cluster_tests.tsv`. Sites marked `on_strain_segment` in
   `flagged_insertions.xlsx` are probably inherited, not somatic
   ([Strain segments](strain_segments.md)). Read support at the level of the animal's shared sites
   points the same way.
2. **Review the flagged sites.** Start with the sites where `possible_novel_insertion` is TRUE and
   check them with the evidence files in `evidence/`, following the
   [validation rules](../analysis/validation.md). The `failed_rules` column says why other sites
   were not flagged.
3. **Record the outcome.** Fill in a `classification` column (TRUE for validated insertions) and a
   `source` column with the source element.
4. **Estimate allele frequencies.** The workflow's `vaf/vaf.xlsx` uses the automated flag and the
   BLAT source. For the validated sites, set `vaf: site_table` to your validated table and
   `vaf: classification_column` to `classification`, and rerun the workflow; only the VAF rules
   run again. See [Allele frequencies](output.md#allele-frequencies).
