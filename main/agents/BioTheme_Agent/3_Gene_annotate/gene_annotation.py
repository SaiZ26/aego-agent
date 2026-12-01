import pandas as pd
import requests
import json
import sys
from pathlib import Path

# Optional: KEGG pathway id -> name resolution (main/go_enrich/kegg_names.py)
try:
    from go_enrich.kegg_names import fetch_kegg_pathway_names
    _HAVE_KEGG_NAMES = True
except Exception:
    _HAVE_KEGG_NAMES = False


# Columns kept in GeneProfiler.json (reduced display schema).
# Removed:
#   - converted_gene_id: dropped by request (the ID conversion mapping is saved separately
#     by Stage1 as geneprofiler_agent/gene_id_conversion_map.csv, not in this file).
#   - Entry (UniProt accession): Stage2's STRING PPI queries depend on it; to restore PPI,
#     add "Entry" back to this list.
KEEP_COLS = ["Gene ID", "Function", "Family", "Domains",
             "Subcellular_location", "Gene Ontology", "KEGG pathway"]


class GeneProfiler:
    """
    Gene functional annotation agent.

    Data source: agent/species/gene-info/<taxid>[_<genome>].csv (key gene_id).
    Uses the resolver-provided input→converted mapping to left-join the input genes
    (possibly in any namespace) onto the gene-info functional annotations; ID conversion
    happens internally and is **not written to the output** (the conversion mapping is
    saved separately by Stage1 as gene_id_conversion_map.csv).

    The output keeps only the display columns (KEEP_COLS): gene ID +
    function/family/domains/subcellular location/GO.
    """

    def __init__(self, gene_info_path, input_genes, gene_id_mapping, species):
        self.gene_info_path = gene_info_path
        self.input_genes = list(input_genes)
        # gene_id_mapping: [{"input_gene", "converted_gene", "converted", ...}, ...] (aligned with input_genes)
        self.gene_id_mapping = gene_id_mapping or [
            {"input_gene": g, "converted_gene": g, "converted": False} for g in self.input_genes
        ]
        self.species = species

    def get_uniprot_info(self):
        # 1. Build the baseline table from the mapping. Internal double-underscore column names
        # avoid collisions with gene-info columns (e.g. 'Gene ID')
        base_rows = [{
            "__input__": m.get("input_gene", ""),
            "__converted__": m.get("converted_gene", m.get("input_gene", "")),
        } for m in self.gene_id_mapping]
        df_base = pd.DataFrame(base_rows)

        # 2. Read the gene-info functional annotations
        database = pd.read_csv(self.gene_info_path, low_memory=False, encoding='utf-8-sig')
        cols_lower = {c.lower(): c for c in database.columns}

        # Locate the gene key column: compatible with 'Gene ID' (annotation format) and 'gene_id'
        key_col = None
        for cand in ("gene id", "gene_id"):
            if cand in cols_lower:
                key_col = cols_lower[cand]
                break
        if key_col is None:
            key_col = database.columns[0]

        # 3. Rename the key column to __key__ before merging (conversion is transparent to the
        # caller and not written to the output)
        database = database.rename(columns={key_col: "__key__"})
        df_merged = df_base.merge(database, left_on="__converted__", right_on="__key__", how="left")

        # 4. Gene ID = original input gene ID; keep only the KEEP_COLS display columns
        df_merged["Gene ID"] = df_merged["__input__"]
        present = {str(c): c for c in df_merged.columns}
        out_cols = [present[c] for c in KEEP_COLS if c in present]
        if "Gene ID" not in out_cols:
            out_cols.insert(0, "Gene ID")

        info_profiler = df_merged[out_cols].copy()
        info_profiler = info_profiler.drop_duplicates(subset=["Gene ID"], keep="first")
        info_profiler = info_profiler.reset_index(drop=True)
        info_profiler = self._attach_kegg_pathways(info_profiler)
        return info_profiler

    def _attach_kegg_pathways(self, df: pd.DataFrame) -> pd.DataFrame:
        """Attach the 'KEGG pathway' column: read the gene→KEGG pathway_id mapping from
        species/gokegg/cache/<stem>_kegg_from_gokegg.csv, then resolve pathway_ids to pathway
        names with go_enrich.kegg_names (local cache hit first; missing ones go to rest.kegg.jp).

        Fault tolerance: when the cache file is missing / columns mismatch / kegg_names is not
        installed / resolution raises, the column stays empty and the main flow is unaffected.
        stem comes from gene_info_path (shares the <taxid>_<genome> prefix with the gokegg cache).
        """
        df = df.copy()
        df["KEGG pathway"] = ""
        try:
            gi = Path(self.gene_info_path)
            cache_dir = gi.parent.parent / "gokegg" / "cache"
            # Prefer the exact stem; under NCBI tokens gene-info/<taxid>.csv's stem lacks the token,
            # but the cache file name is <taxid>_NCBI_kegg_from_gokegg.csv -> fall back to taxid-prefix glob
            kegg_csv = cache_dir / f"{gi.stem}_kegg_from_gokegg.csv"
            if not kegg_csv.is_file():
                cands = sorted(cache_dir.glob(f"{self.species}*_kegg_from_gokegg.csv"))
                kegg_csv = cands[0] if cands else kegg_csv
            if not kegg_csv.is_file():
                return df
            kegg_df = pd.read_csv(kegg_csv)
            if "pathway_id" not in kegg_df.columns or "gene_id" not in kegg_df.columns:
                return df
            gene2pws: dict = {}
            for pid, gid in zip(kegg_df["pathway_id"].astype(str),
                                kegg_df["gene_id"].astype(str)):
                pid, gid = pid.strip(), gid.strip()
                if pid and gid and gid.lower() != "nan":
                    gene2pws.setdefault(gid, []).append(pid)
            gene2pws = {g: sorted(set(ps)) for g, ps in gene2pws.items()}
            all_pids = sorted({p for ps in gene2pws.values() for p in ps})
            name_map = {}
            if _HAVE_KEGG_NAMES and all_pids:
                # Pass cache_path explicitly: kegg_names' default path points at the repo root, but
                # the actual cache lives under main/species
                name_map = fetch_kegg_pathway_names(
                    all_pids, cache_path=cache_dir / "kegg_pathway_names.json")

            def _fmt(gid):
                ps = gene2pws.get(gid)
                if not ps:
                    return ""
                # Keep only pathway names, no pathway_id prefix
                return "; ".join(name_map[p] for p in ps if p in name_map)

            df["KEGG pathway"] = [_fmt(g) for g in df["Gene ID"]]
        except Exception as e:
            print(f"⚠️  [GeneProfiler] failed to attach KEGG pathways: {e}", file=sys.stderr)
        return df
