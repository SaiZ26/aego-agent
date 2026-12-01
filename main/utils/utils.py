#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PlantGeneAgent 共享工具函数
============================
提供通用基因 ID 解析器 GeneIdResolver（把任意输入命名空间转换到 gokegg 的
gene_id）及其辅助函数，以及带时间戳的日志函数 log。
"""

import csv
import os
import re
from datetime import datetime
from typing import Any, Dict, List, Optional, Tuple

import pandas as pd


def log(msg: str) -> None:
    """带时间戳的日志输出"""
    ts = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    print(f"[{ts}] {msg}", flush=True)


# ---------------------------------------------------------------------------
# 基因 ID isoform 归一化 (输入带蛋白 isoform 后缀 .n.m, 参考为基因级 .n 时剥离)
# ---------------------------------------------------------------------------
def load_gokegg_gene_ids(gokegg_csv) -> set:
    """加载 gokegg csv 的 gene_id 列为集合 (参考命名空间)。"""
    out: set = set()
    try:
        with open(gokegg_csv, encoding="utf-8-sig") as f:
            for row in csv.DictReader(f):
                g = (row.get("gene_id") or "").strip()
                if g and g != "nan":
                    out.add(g)
    except OSError:
        pass
    return out


def isoform_match_rate(genes, ref_set) -> float:
    """基因对参考命名空间的命中率 (兼容 isoform 后缀): 精确命中 或 剥末段后命中 都算命中。"""
    if not genes:
        return 0.0
    hit = sum(1 for g in genes
              if g in ref_set or ("." in g and g.rsplit(".", 1)[0] in ref_set))
    return hit / len(genes)


def normalize_genes_to_ref(genes, ref_set):
    """按参考命名空间归一化基因 ID: 原值不在 ref 时, 若剥末位 .段(isoform) 后命中 ref 则用剥后值。
    返回 (normalized_list, n_changed)。ref_set 为空时不做处理。"""
    norm: list = []
    changed = 0
    for g in genes:
        if not ref_set or g in ref_set:
            norm.append(g)
        elif "." in g:
            s = g.rsplit(".", 1)[0]
            if s in ref_set:
                norm.append(s)
                changed += 1
            else:
                norm.append(g)
        else:
            norm.append(g)
    return norm, changed


# =========================================================
# 通用基因 ID 解析器 GeneIdResolver
# =========================================================
# 设计目标：
#   给定 species_id，自动定位 species/gokegg/<taxid>.csv（目标命名空间，
#   即"可直接分析"的 gene_id）与 species/id_xref/<taxid>.csv（ID 映射表），
#   按「列重叠」自动检测输入基因属于 id_xref 的哪一列（源列）、目标命名空间
#   对应哪一列（目标列），从而把任意输入命名空间转换到 gokegg 的 gene_id。
#
#   - 若输入已大部分落在目标命名空间 → 视为可直接使用，不做转换（identity）。
#   - 若物种无 id_xref 文件（如 3702 拟南芥、3847 大豆）且输入不匹配目标 →
#     返回 identity 并告警（无法转换）。
#
# 关键修正：玉米(4577) 的 gokegg gene_id 是 NCBI LOC，故目标列自动选
#   ncbi_gene_id（而非旧的 v4→v5），输入 v4/LOC 均可被正确解析。

# 10 作物 taxid → 名称（与 crop_species_mapping.tsv 一致）
SPECIES_NAMES: Dict[str, str] = {
    "3702": "Arabidopsis thaliana",
    "39947": "Oryza sativa (Rice)",
    "4072": "Capsicum annuum (Pepper)",
    "3847": "Glycine max (Soybean)",
    "3635": "Gossypium hirsutum (Cotton)",
    "3708": "Brassica napus (Rape)",
    "4565": "Triticum aestivum (Wheat)",
    "4081": "Solanum lycopersicum (Tomato)",
    "4113": "Solanum tuberosum (Potato)",
    "4577": "Zea mays (Maize)",
}


def _peek_has_header(path: str, sep: str = ",", nrows: int = 5) -> bool:
    """探测 CSV 首行是否为表头。

    启发式：比较首行与第二行中「含数字的单元格占比」。表头行含数字的单元格
    通常比数据行少（如 'v4_gene_id' 含 1 个数字 vs 'Zm00001d001766' 全是数字）。
    若第二行含数字占比 > 首行 → 判定首行是表头。
    """
    try:
        peek = pd.read_csv(path, sep=sep, header=None, nrows=nrows, encoding='utf-8-sig', dtype=str)
    except Exception:
        return True  # 读取失败时保守地按有表头处理
    if peek.empty or peek.shape[0] < 2:
        return True

    def digit_frac(cells):
        vals = [str(v) for v in cells if str(v).strip() and str(v) != 'nan']
        if not vals:
            return 0.0
        return sum(1 for v in vals if re.search(r'\d', v) is not None) / len(vals)

    first = peek.iloc[0].tolist()
    second = peek.iloc[1].tolist()
    return digit_frac(second) > digit_frac(first)


def _expand_values(series: pd.Series) -> set:
    """把一列（可能含逗号拼接的多值单元）展开为去重集合。"""
    out: set = set()
    for v in series.dropna().astype(str):
        if v == 'nan':
            continue
        for tok in v.split(','):
            tok = tok.strip()
            if tok:
                out.add(tok)
    return out


# 蛋白 isoform 小数后缀，如 A01p00010.1_BnaDAR / AT1G12345.1 → 去掉 .N 后缀
_ISOFORM_RE = re.compile(r"\.\d+(?=_|$)")


def _normalize_isoform(tok: str) -> str:
    """去掉蛋白 isoform 小数后缀（.N），用于跨命名空间匹配。

    例：'A01p00010.1_BnaDAR' -> 'A01p00010_BnaDAR'；'AT1G12345.2' -> 'AT1G12345'。
    仅剥离 _ 前或行尾的 .N，对不含该模式的 ID 原样返回。
    """
    return _ISOFORM_RE.sub("", tok)


class GeneIdResolver:
    """通用基因 ID 解析器：把输入基因 ID 转换到 gokegg 的 gene_id 命名空间。"""

    def __init__(self, species_id: str, gokegg_dir: str, id_xref_dir: str,
                 no_convert_frac: float = 0.5, only_first: bool = True):
        self.species_id = str(species_id)
        self.gokegg_dir = gokegg_dir
        self.id_xref_dir = id_xref_dir
        self.no_convert_frac = no_convert_frac
        self.only_first = only_first
        self.species_name = SPECIES_NAMES.get(self.species_id, self.species_id)
        # 是否对目标列做 isoform 小数规范化（精确重叠不足时自动开启，见 _detect_columns）
        self._normalize_dst = False

    # ---- 路径定位 ----
    def gokegg_path(self) -> str:
        return os.path.join(self.gokegg_dir, f"{self.species_id}.csv")

    def id_xref_path(self) -> Optional[str]:
        p = os.path.join(self.id_xref_dir, f"{self.species_id}.csv")
        return p if os.path.exists(p) else None

    # ---- 加载目标命名空间 ----
    def _load_target_set(self) -> Optional[set]:
        path = self.gokegg_path()
        if not os.path.exists(path):
            log(f"⚠️  [Resolver] gokegg 文件不存在: {path}")
            return None
        try:
            df = pd.read_csv(path, usecols=['gene_id'], dtype=str, encoding='utf-8-sig')
        except Exception:
            df = pd.read_csv(path, dtype=str, encoding='utf-8-sig')
            if 'gene_id' not in df.columns:
                df.columns = ['gene_id'] + list(df.columns[1:])
        return set(df['gene_id'].dropna().astype(str).str.strip()) - {''}

    # ---- 加载 id_xref ----
    def _load_id_xref(self) -> Optional[pd.DataFrame]:
        path = self.id_xref_path()
        if not path:
            return None
        has_header = _peek_has_header(path)
        df = pd.read_csv(path, header=0 if has_header else None,
                         dtype=str, encoding='utf-8-sig', keep_default_na=False)
        if not has_header:
            df.columns = [f"col{i}" for i in range(df.shape[1])]
        return df

    # ---- 主入口 ----
    def resolve(self, input_genes: List[str]) -> Tuple[List[str], List[Dict[str, Any]]]:
        """
        解析并转换输入基因列表。

        Returns:
            (converted_genes, mapping)
            - converted_genes: 与输入等长、对齐的转换后基因 ID 列表（未命中者保留原值）。
            - mapping: [{"input_gene": ..., "converted_gene": ..., "converted": bool}, ...]（按输入顺序）。
        """
        inputs = [str(g).strip() for g in (input_genes or [])]
        input_set = set(inputs)

        target_set = self._load_target_set()
        if target_set is None:
            # 没有 gokegg 目标集，无法判定，直接 identity
            log(f"⚠️  [Resolver] 无 gokegg 目标集，物种 {self.species_id} 跳过 ID 转换")
            return self._identity(inputs)

        if inputs:
            frac = len(input_set & target_set) / len(input_set)
        else:
            frac = 0.0
        log(f"🧬 [Resolver] 物种 {self.species_id} ({self.species_name}) | "
            f"输入 {len(inputs)} 条 | 与 gokegg 目标命名空间直接匹配 {frac*100:.1f}%")

        # 情况 1：输入已大部分落在目标命名空间 → 直接使用
        if frac >= self.no_convert_frac:
            log(f"✅ [Resolver] 输入已是可直接分析的命名空间，无需转换")
            return self._identity(inputs)

        # 情况 2：需要通过 id_xref 转换
        xref = self._load_id_xref()
        if xref is None or xref.empty:
            log(f"⚠️  [Resolver] 物种 {self.species_id} 无 id_xref 映射文件，"
                f"无法把输入转换到 gokegg 命名空间，保留原 ID（可能影响富集命中率）")
            return self._identity(inputs)

        src_col, dst_col = self._detect_columns(xref, input_set, target_set)
        if not src_col or not dst_col:
            log(f"⚠️  [Resolver] 无法在 id_xref 中定位 源列/目标列，保留原 ID")
            return self._identity(inputs)

        src_map = self._build_src_to_dst(xref, src_col, dst_col)
        converted = []
        mapping = []
        hit = 0
        for g in inputs:
            c = src_map.get(g)
            if c:
                hit += 1
                converted.append(c)
                mapping.append({"input_gene": g, "converted_gene": c, "converted": True})
            else:
                converted.append(g)
                mapping.append({"input_gene": g, "converted_gene": g, "converted": False})
        log(f"🔁 [Resolver] {src_col} → {dst_col}：转换命中 {hit}/{len(inputs)} 条")
        return converted, mapping

    # ---- 辅助 ----
    def _identity(self, inputs: List[str]) -> Tuple[List[str], List[Dict[str, Any]]]:
        converted = list(inputs)
        mapping = [{"input_gene": g, "converted_gene": g, "converted": False} for g in inputs]
        return converted, mapping

    def _detect_columns(self, xref: pd.DataFrame, input_set: set, target_set: set) -> Tuple[Optional[str], Optional[str]]:
        """按列重叠选择源列（与 input 重叠最大）与目标列（与 target 重叠最大）。

        目标侧先做精确重叠；若精确重叠为 0（常见于 id_xref 用 isoform 小数
        `A01p00010.1_BnaDAR` 而 gokegg 目标是无小数 `A01p00010_BnaDAR`），则
        回退到 isoform 规范化后的重叠比较，并置 self._normalize_dst=True，
        使 _build_src_to_dst 输出的目标值落在 gokegg 命名空间。
        """
        src_col, src_best = None, 0
        dst_col, dst_best = None, 0
        for col in xref.columns:
            vals = _expand_values(xref[col])
            if not vals:
                continue
            s = len(vals & input_set)
            if s > src_best:
                src_best, src_col = s, col
            d = len(vals & target_set)
            if d > dst_best:
                dst_best, dst_col = d, col
        if src_best == 0:
            src_col = None
        # 精确目标重叠不足 → 尝试 isoform 规范化后重叠（target 自身通常已无小数）
        if dst_best == 0 and target_set:
            norm_target = {_normalize_isoform(t) for t in target_set}
            for col in xref.columns:
                vals = _expand_values(xref[col])
                if not vals:
                    continue
                d = len({_normalize_isoform(v) for v in vals} & norm_target)
                if d > dst_best:
                    dst_best, dst_col = d, col
            if dst_col is not None:
                self._normalize_dst = True
        else:
            self._normalize_dst = False
        if dst_best == 0:
            dst_col = None
        return src_col, dst_col

    def _build_src_to_dst(self, xref: pd.DataFrame, src_col: str, dst_col: str) -> Dict[str, str]:
        """构建 源值 → 目标值 字典。源列支持逗号多值（每个 token 都映射）；目标列多值时按 only_first 取首个。

        若 _detect_columns 开启了 isoform 规范化，目标值会再去掉 .N 小数后缀，
        使转换结果落在 gokegg 目标命名空间（无小数）。
        """
        out: Dict[str, str] = {}
        for _, row in xref.iterrows():
            dst_raw = str(row.get(dst_col, '')).strip()
            if not dst_raw or dst_raw == 'nan':
                continue
            if self.only_first:
                dst_val = dst_raw.split(',')[0].strip()
            else:
                dst_val = dst_raw
            if not dst_val:
                continue
            if self._normalize_dst:
                dst_val = _normalize_isoform(dst_val)
            src_raw = str(row.get(src_col, '')).strip()
            if not src_raw or src_raw == 'nan':
                continue
            for tok in src_raw.split(','):
                tok = tok.strip()
                if tok and tok not in out:
                    out[tok] = dst_val
        return out
