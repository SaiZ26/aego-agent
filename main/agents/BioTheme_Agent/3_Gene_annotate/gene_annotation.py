import pandas as pd
import requests
import json
import sys
from pathlib import Path

# 可选: KEGG pathway id -> name 解析 (main/go_enrich/kegg_names.py)
try:
    from go_enrich.kegg_names import fetch_kegg_pathway_names
    _HAVE_KEGG_NAMES = True
except Exception:
    _HAVE_KEGG_NAMES = False


# GeneProfiler.json 保留的列（精简展示 schema）。
# 已移除：
#   - converted_gene_id：按需求删除（ID 转换映射另由 Stage1 保存为
#     geneprofiler_agent/gene_id_conversion_map.csv，不在此文件里）。
#   - Entry(UniProt accession)：Stage2 的 STRING PPI 查询依赖它；如需恢复 PPI，
#     在此列表中加回 "Entry" 即可。
KEEP_COLS = ["Gene ID", "Function", "Family", "Domains",
             "Subcellular_location", "Gene Ontology", "KEGG pathway"]


class GeneProfiler:
    """
    基因功能注释 Agent。

    数据源：agent/species/gene-info/<taxid>[_<genome>].csv（键 gene_id）。
    用解析器给出的 input→converted 映射，把输入基因（可能在任意命名空间）左连接到
    gene-info 的功能注释上；ID 转换在内部完成，**不写进输出**（转换映射另由 Stage1
    保存为 gene_id_conversion_map.csv）。

    输出仅保留展示列（KEEP_COLS）：基因 ID + 功能/家族/蛋白域/亚细胞定位/GO。
    """

    def __init__(self, gene_info_path, input_genes, gene_id_mapping, species):
        self.gene_info_path = gene_info_path
        self.input_genes = list(input_genes)
        # gene_id_mapping: [{"input_gene", "converted_gene", "converted", ...}, ...]（与 input_genes 对齐）
        self.gene_id_mapping = gene_id_mapping or [
            {"input_gene": g, "converted_gene": g, "converted": False} for g in self.input_genes
        ]
        self.species = species

    def get_uniprot_info(self):
        # 1. 由映射构建基准表。用内部双下划线列名，避免与 gene-info 的列（如 'Gene ID'）冲突
        base_rows = [{
            "__input__": m.get("input_gene", ""),
            "__converted__": m.get("converted_gene", m.get("input_gene", "")),
        } for m in self.gene_id_mapping]
        df_base = pd.DataFrame(base_rows)

        # 2. 读取 gene-info 功能注释
        database = pd.read_csv(self.gene_info_path, low_memory=False, encoding='utf-8-sig')
        cols_lower = {c.lower(): c for c in database.columns}

        # 定位基因键列：兼容 'Gene ID'（注释格式）与 'gene_id'
        key_col = None
        for cand in ("gene id", "gene_id"):
            if cand in cols_lower:
                key_col = cols_lower[cand]
                break
        if key_col is None:
            key_col = database.columns[0]

        # 3. 把键列统一改名 __key__ 再 merge（转换对调用方透明，不写进输出）
        database = database.rename(columns={key_col: "__key__"})
        df_merged = df_base.merge(database, left_on="__converted__", right_on="__key__", how="left")

        # 4. Gene ID = 原始输入基因 ID；只保留 KEEP_COLS 展示列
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
        """附加 'KEGG pathway' 列：从 species/gokegg/cache/<stem>_kegg_from_gokegg.csv
        读取 基因→KEGG pathway_id 映射，再用 go_enrich.kegg_names 把 pathway_id 解析成
        通路名（命中本地缓存优先，缺失的走 rest.kegg.jp）。

        容错：cache 文件缺失 / 列不匹配 / kegg_names 未装 / 解析异常 时，该列留空，不影响主流程。
        stem 取自 gene_info_path（与 gokegg cache 共享 <taxid>_<genome> 前缀）。
        """
        df = df.copy()
        df["KEGG pathway"] = ""
        try:
            gi = Path(self.gene_info_path)
            cache_dir = gi.parent.parent / "gokegg" / "cache"
            # 优先精确 stem; NCBI token 下 gene-info/<taxid>.csv 的 stem 不含 token,
            # 但 cache 文件名是 <taxid>_NCBI_kegg_from_gokegg.csv -> 回退按 taxid 前缀 glob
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
                # 显式传 cache_path: kegg_names 默认路径指向 repo 根, 实际缓存在 main/species 下
                name_map = fetch_kegg_pathway_names(
                    all_pids, cache_path=cache_dir / "kegg_pathway_names.json")

            def _fmt(gid):
                ps = gene2pws.get(gid)
                if not ps:
                    return ""
                # 只保留 pathway name, 不输出 pathway_id 前缀
                return "; ".join(name_map[p] for p in ps if p in name_map)

            df["KEGG pathway"] = [_fmt(g) for g in df["Gene ID"]]
        except Exception as e:
            print(f"⚠️  [GeneProfiler] 附加 KEGG pathway 失败: {e}", file=sys.stderr)
        return df
