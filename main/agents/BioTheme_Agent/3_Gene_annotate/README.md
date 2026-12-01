# Geneprofiler module overview

## Module role

Geneprofiler joins the input genes with the species-specific gene annotation table and
produces a unified functional annotation table for downstream evidence mapping, gene
prioritization, and mechanism analysis. The module only performs local table reading and ID
mapping; it calls no LLM and does not query UniProt online.

The public interface is the `GeneProfiler` class and its `get_uniprot_info()` method.

## Input data

Initializing `GeneProfiler` requires the following data:

- `gene_info_path`: species-specific gene annotation CSV. The program prefers `Gene ID` or
  `gene_id` as the join key; when neither exists, the first column is used.
- `input_genes`: the raw list of input gene IDs. List order establishes the input-gene
  baseline table.
- `gene_id_mapping`: the mapping between input IDs and annotation-table IDs. Each record
  typically contains `input_gene`, `converted_gene`, and `converted`. When no mapping is
  provided, input IDs and converted IDs are treated as identical.
- `species`: species identifier. The class currently stores this value but does not use it
  in the annotation join.

The annotation CSV may contain more fields; the module keeps only the predefined display
fields. The ID conversion mapping is produced by the upstream genome resolver and is not
written into the final annotation table.

## Logic

1. Build a baseline table containing raw IDs and converted IDs from `gene_id_mapping`.
2. Read the gene annotation CSV as UTF-8 and determine the annotation table's gene key
   column.
3. Left-join the input gene table with the annotation table using the converted IDs. Input
   genes without annotation hits are still retained, with empty related fields.
4. Restore `Gene ID` in the output to the original user-provided input IDs, so downstream
   results keep the original gene namespace.
5. Keep only the designated functional annotation fields and deduplicate by `Gene ID`. If
   the same input gene appears multiple times, the first record is kept.

## Output

`get_uniprot_info()` returns a `pandas.DataFrame`. Depending on the columns actually present
in the annotation table, the result may include:

- `Gene ID`: original input gene ID;
- `Function`: gene or protein functional description;
- `Family`: protein family information;
- `Domains`: protein domain information;
- `Subcellular_location`: subcellular localization;
- `Gene Ontology`: GO annotations.

Columns absent from the source annotation table are not fabricated (except `Gene ID`). The
module itself writes no files; the run entry `run_BioTheme_Agent.py` (stage 3_Gene_annotate,
which drives `geneprofiler_driver.py`) saves the returned table as
`geneprofiler_agent/GeneProfiler.json`, and additionally saves `gene_id_conversion_map.csv`
when an ID conversion occurred (published to `BioTheme_Agent/3_Gene_annotate/` after the
run finishes).

## Upstream / downstream relationships

Upstream, the reference genome resolver provides the input genes, the conversion mapping,
and the species annotation table. The output gene functional annotations are used by
Evidencemap to add Planteome information and build semantic gene-theme mappings, and are
also read by Geneprioritizer and the theme-mechanism chain modules.
