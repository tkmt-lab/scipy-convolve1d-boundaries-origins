"""Compare the visible technical note table, generated counts and supplied observations."""
import argparse
from html.parser import HTMLParser
import re
import sys
from pathlib import Path

import finite_tables
import fixed_tables

UNITS = {
    "finite_vectors": "五つの境界で定義和と照合した出力ベクトル数（入力ラベル別）",
    "finite_coords": "上記ベクトルで照合した出力座標の延べ数",
    "transpose_pairs": "wrap で転置を照合した行列対数",
    "mirror_matrices": "mirror で重み付き自己随伴性を照合した行列数",
    "mode_pairs": "信号・核・原点を固定して比べた境界モードの無順序対数",
    "mode_distinct": "全長出力で区別できる境界モードの無順序対数",
    "mode_equal": "全長出力が等しい境界モードの無順序対数",
    "origin_pairs": "信号・核・モードを固定して比べた合法原点の無順序対数",
    "origin_distinct": "全長出力で区別できる合法原点の無順序対数",
    "origin_equal": "全長出力が等しい合法原点の無順序対数",
    "origin_saved_coords": "各群の採用集合で全呼出しから保存した座標の延べ数",
    "accepted_cells": "二版で採用した回帰セル数（版と試験入力の組）",
    "accepted_coords": "採用セルで照合したベクトル・行列の座標の延べ数",
    "rounding_hold_cells": "丸めのため診断に留めた回帰セル数",
    "excluded_cells": "指定版の検証対象外とした回帰セル数",
}

HEADERS = {("指標", "値", "単位"), ("key", "値", "意味・単位")}
FENCE = re.compile(r" {0,3}(`{3,}|~{3,})(.*)")
COMMENT = re.compile(r"<\x21--")
PIPE = re.compile(r" {0,3}\|(.+)\|[ \t]*")


class HTMLBlock(HTMLParser):
    """Track the end of a raw HTML container, including nested elements."""
    void = set("area base br col embed hr img input link meta param source track wbr".split())

    def __init__(self):
        super().__init__()
        self.stack = []

    def handle_starttag(self, tag, attrs):
        if tag not in self.void:
            self.stack.append(tag)

    def handle_endtag(self, tag):
        if tag in self.stack:
            last = len(self.stack) - 1 - self.stack[::-1].index(tag)
            del self.stack[last:]


def visible_lines(text):
    """Skip comments and fenced examples without joining their neighbours."""
    fence = ""
    in_comment = False
    html = HTMLBlock()
    raw_until_blank = False
    for line in text.splitlines():
        if html.stack or html.rawdata:
            html.feed(line + "\n")
            yield ""
            continue
        if raw_until_blank:
            if not line.strip():
                raw_until_blank = False
            yield ""
            continue
        mark = FENCE.fullmatch(line)
        if fence:
            if mark and mark[1][0] == fence[0] and len(mark[1]) >= len(fence) and not mark[2].strip():
                fence = ""
            yield ""
            continue
        if not in_comment and mark and not (mark[1][0] == "`" and "`" in mark[2]):
            fence = mark[1]
            yield ""
            continue
        if in_comment or COMMENT.search(line):
            visible = []
            pos = 0
            while True:
                if in_comment:
                    end = line.find("-->", pos)
                    if end < 0:
                        break
                    in_comment = False
                    pos = end + 3
                start = COMMENT.search(line, pos)
                if not start:
                    visible.append(line[pos:])
                    break
                visible.append(line[pos:start.start()])
                pos = start.end()
                in_comment = True
            line = "".join(visible)
        if re.match(r"^ {0,3}<[/!A-Za-z?]", line):
            html.feed(line + "\n")
            raw_until_blank = True
            yield ""
            continue
        yield line


def cells(line):
    match = PIPE.fullmatch(line)
    return tuple(field.strip() for field in match[1].split("|")) if match else ()


def paper_rows(text):
    lines = list(visible_lines(text))
    starts = [i for i, line in enumerate(lines) if cells(line) in HEADERS]
    if len(starts) != 1:
        raise ValueError(f"paper: expected one visible metrics table, found {len(starts)}")
    start = starts[0]
    bars = cells(lines[start + 1]) if start + 1 < len(lines) else ()
    if len(bars) != 3 or not all(re.fullmatch(r":?-{3,}:?", bar) for bar in bars):
        raise ValueError("paper: expected a three-column delimiter row")
    rows = []
    for line in lines[start + 2:]:
        if not line.strip():
            break
        fields = cells(line)
        if len(fields) != 3:
            raise ValueError("paper: malformed metric row or missing blank line after table")
        key, value, unit = fields
        if key.startswith("`") and key.endswith("`"):
            key = key[1:-1]
        if key not in UNITS:
            raise ValueError(f"paper: unregistered metric {key!r}")
        if unit != UNITS[key]:
            raise ValueError(f"paper: {key} unit {unit!r}, expected {UNITS[key]!r}")
        rows.append((key, value))
    return rows


def read_text(path):
    if not path.is_file() or path.is_symlink() or path.stat().st_size > 2 * 1024 * 1024:
        raise ValueError(f"{path.name}: expected a regular file up to 2 MiB")
    return path.read_text(encoding="utf-8")


def counts(rows, label):
    from check import METRIC_MAX

    result = {}
    for fields in rows:
        if len(fields) != 2:
            raise ValueError(f"{label}: expected a key and a count")
        key, value = fields
        if key not in UNITS or key in result:
            raise ValueError(f"{label}: unregistered or duplicate metric {key!r}")
        if not re.fullmatch(r"0|[1-9][0-9]{0,9}", value) or int(value) > METRIC_MAX[key]:
            raise ValueError(f"{label}: {key} invalid count {value!r}")
        result[key] = int(value)
    if result.keys() != UNITS.keys():
        raise ValueError(f"{label}: missing metrics {sorted(UNITS.keys() - result.keys())}")
    return result


def check(paper, metrics):
    lines = read_text(metrics).splitlines()
    if not lines or lines[0] != "key\tvalue":
        raise ValueError("metrics.tsv: expected key and value columns")
    generated = counts((line.split("\t") for line in lines[1:]), "metrics.tsv")
    manuscript = counts(paper_rows(read_text(paper)), "paper")
    for key in UNITS:
        if manuscript[key] != generated[key]:
            raise ValueError(f"{key}: paper={manuscript[key]}, metrics.tsv={generated[key]}")
    _, finite = finite_tables.build()
    _, fixed = fixed_tables.build()
    measured = {**finite, **fixed}
    if finite.keys() & fixed.keys() or measured.keys() != UNITS.keys():
        raise ValueError("observations: missing, extra or overlapping metric keys")
    for key in UNITS:
        if measured[key] != generated[key]:
            raise ValueError(f"{key}: observations={measured[key]}, paper and TSV={generated[key]}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--paper", type=Path, required=True)
    parser.add_argument("--metrics", type=Path, required=True)
    args = parser.parse_args()
    try:
        check(args.paper, args.metrics)
    except (OSError, ValueError, KeyError, IndexError, ArithmeticError) as exc:
        print(f"FAIL {exc}", file=sys.stderr)
        return 1
    print(f"OK {len(UNITS)} visible values and units match the TSV and observations")
    return 0


if __name__ == "__main__":
    sys.exit(main())
