#!/usr/bin/env python3
"""简化版 01.py: 矩阵构建 / 基因查询+序列查找 / 样本去重。"""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path
from typing import Iterable

COMMON_META_COLS = {
    "Gene",
    "Non-unique Gene name",
    "Annotation",
    "No. isolates",
    "No. sequences",
    "Avg sequences per isolate",
    "Genome Fragment",
    "Order within Fragment",
    "Accessory Fragment",
    "Accessory Order with Fragment",
    "QC",
    "Min group size nuc",
    "Max group size nuc",
    "Avg group size nuc",
}

DEDUP_FIELDS = [
    "strain",
    "isolate",
    "BioSample ID",
    "collection date",
    "geographic location",
    "assembly level",
    "submitter",
]


def discover_table_files(input_path: str) -> list[Path]:
    path = Path(input_path)
    if path.is_file():
        return [path]
    if path.is_dir():
        files = sorted([*path.glob("*.csv"), *path.glob("*.tsv")])
        if not files:
            raise FileNotFoundError(f"目录下未找到 csv/tsv 文件: {input_path}")
        return files
    raise FileNotFoundError(f"路径不存在: {input_path}")


def read_table(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    sep = "\t" if path.suffix.lower() == ".tsv" else ","
    with path.open("r", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter=sep)
        headers = reader.fieldnames or []
        rows = [{k: (v or "") for k, v in row.items()} for row in reader]
    return headers, rows


def write_csv(path: Path, headers: list[str], rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=headers)
        writer.writeheader()
        writer.writerows(rows)


def normalize_text(value: object) -> str:
    text = str(value).strip()
    if text.lower() in {"", "nan", "none", "na", "n/a", "null"}:
        return ""
    return re.sub(r"\s+", " ", text).lower()


def find_sample_columns(headers: list[str]) -> list[str]:
    if not headers:
        return []
    gene_col = headers[0]
    return [c for c in headers if c != gene_col and c not in COMMON_META_COLS]


def build_presence_matrix(files: Iterable[Path]) -> tuple[list[str], list[str], dict[str, set[str]]]:
    sample_gene_map: dict[str, set[str]] = {}
    all_genes: set[str] = set()

    for file in files:
        headers, rows = read_table(file)
        if not headers:
            continue
        gene_col = headers[0]
        sample_cols = find_sample_columns(headers)

        for row in rows:
            gene = row.get(gene_col, "").strip()
            if not gene:
                continue
            all_genes.add(gene)
            for sample in sample_cols:
                if row.get(sample, "").strip():
                    sample_gene_map.setdefault(sample, set()).add(gene)

    return sorted(all_genes), sorted(sample_gene_map.keys()), sample_gene_map


def run_matrix(args: argparse.Namespace) -> None:
    genes, samples, sample_gene_map = build_presence_matrix(discover_table_files(args.input))
    headers = ["Gene", *samples]
    rows = []
    for gene in genes:
        row = {"Gene": gene}
        for sample in samples:
            row[sample] = "1" if gene in sample_gene_map.get(sample, set()) else "0"
        rows.append(row)
    write_csv(Path(args.output), headers, rows)
    print(f"✅ 矩阵已输出: {args.output} (基因 {len(genes)} × 样本 {len(samples)})")


def run_gene_tools(args: argparse.Namespace) -> None:
    files = discover_table_files(args.input)
    seq_hits: list[dict[str, str]] = []

    for file in files:
        headers, rows = read_table(file)
        if not headers:
            continue
        gene_col = headers[0]
        sample_cols = find_sample_columns(headers)

        if args.gene:
            present = []
            target = normalize_text(args.gene)
            for sample in sample_cols:
                found = any(
                    normalize_text(r.get(gene_col, "")) == target and r.get(sample, "").strip()
                    for r in rows
                )
                if found:
                    present.append(sample)
            print(f"[{file.name}] 基因 {args.gene} 出现在 {len(present)} 个样本")
            if present:
                print("  - " + ", ".join(present))

        if args.seq_query:
            pat = re.compile(args.seq_query, re.IGNORECASE)
            for r in rows:
                gene = r.get(gene_col, "").strip()
                if not gene:
                    continue
                for sample in sample_cols:
                    value = r.get(sample, "").strip()
                    if value and pat.search(value):
                        seq_hits.append(
                            {
                                "file": file.name,
                                "gene": gene,
                                "sample": sample,
                                "match_text": value,
                            }
                        )

    if args.seq_query:
        out = Path(args.output)
        write_csv(out, ["file", "gene", "sample", "match_text"], seq_hits)
        print(f"✅ 序列查找完成: {len(seq_hits)} 条命中，结果输出到 {out}")


def build_dedup_key(row: dict[str, str], col_map: dict[str, str], row_idx: int) -> tuple[str, str]:
    values = {k: normalize_text(row.get(col_map[k], "")) if k in col_map else "" for k in DEDUP_FIELDS}

    if values["BioSample ID"]:
        return ("biosample", values["BioSample ID"])

    fallback = [
        values["strain"],
        values["isolate"],
        values["collection date"],
        values["geographic location"],
        values["assembly level"],
        values["submitter"],
    ]
    if sum(bool(x) for x in fallback) >= 4:
        return ("fallback", "|".join(fallback))

    return ("unique", str(row_idx))


def run_dedup(args: argparse.Namespace) -> None:
    file = Path(args.input)
    headers, rows = read_table(file)
    norm_headers = {normalize_text(h): h for h in headers}

    col_map = {field: norm_headers.get(normalize_text(field), "") for field in DEDUP_FIELDS}
    available = [f for f, c in col_map.items() if c]
    if len(available) < 3:
        raise ValueError(f"可用去重字段不足（识别到 {available}），至少需要 3 个")
    col_map = {k: v for k, v in col_map.items() if v}

    seen = {}
    keep_rows = []
    dup_rows = []

    for i, row in enumerate(rows):
        key = build_dedup_key(row, col_map, i)
        if key in seen:
            dup_rows.append(row)
        else:
            seen[key] = i
            keep_rows.append(row)

    write_csv(Path(args.output), headers, keep_rows)
    write_csv(Path(args.report), headers, dup_rows)

    print("✅ 去重完成")
    print(f"  - 原始行数: {len(rows)}")
    print(f"  - 去重后行数: {len(keep_rows)}")
    print(f"  - 删除重复行: {len(dup_rows)}")
    print(f"  - 去重结果: {args.output}")
    print(f"  - 重复报告: {args.report}")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="半精组矩阵 + 基因查询 + 样本去重")
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_matrix = sub.add_parser("matrix", help="构建 0/1 基因存在矩阵")
    p_matrix.add_argument("-i", "--input", required=True)
    p_matrix.add_argument("-o", "--output", default="pangenome_matrix.csv")
    p_matrix.set_defaults(func=run_matrix)

    p_gene = sub.add_parser("gene", help="基因统计与序列查找")
    p_gene.add_argument("-i", "--input", required=True)
    p_gene.add_argument("--gene", help="基因名（精确匹配）")
    p_gene.add_argument("--seq-query", help="序列关键词/正则")
    p_gene.add_argument("-o", "--output", default="sequence_search_hits.csv")
    p_gene.set_defaults(func=run_gene_tools)

    p_dedup = sub.add_parser("dedup", help="按样本元数据去重")
    p_dedup.add_argument("-i", "--input", required=True)
    p_dedup.add_argument("-o", "--output", default="gene_presence_absence.dedup.csv")
    p_dedup.add_argument("--report", default="gene_presence_absence.duplicates.csv")
    p_dedup.set_defaults(func=run_dedup)

    return parser


def main() -> None:
    args = build_parser().parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
