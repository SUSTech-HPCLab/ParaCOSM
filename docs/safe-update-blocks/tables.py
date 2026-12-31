"""Render the per-size view directly from audited summaries."""
import argparse
from pathlib import Path

from study import read

NAMES = {"AZ": "Amazon", "LJ": "LiveJournal", "LS": "LSBench", "OK": "Orkut-R"}


def render(dest):
    def table(name, *fields):
        return {tuple(r[f] for f in ("ds", "size", *fields)): r
                for r in read(dest / (name + ".csv")) if r["algorithm"] == "all"}

    coverage = table("coverage", "variant", "threads")
    matched = table("matched", "threads")
    scaling = table("scaling", "variant", "cohort")
    lines = [
        "# 按数据集和查询规模查看结果",
        "",
        "[主报告](README.md) · [按算法查看完成率](coverage.csv) · [增量和分阶段时间](matched.csv) · [扩展性](scaling.csv)",
        "",
        "每个文件测四种算法，分母为文件数乘四。超时列按旧版 → 新版列出次数。"
        "共同配对要求两个版本、两档线程都在 6 秒内完成。扩展比是 16 线程累计增量时间除以 32 线程累计增量时间。"
        "最后一列使用新版自身两档都完成的配对，包含新增完成项。",
    ]
    for ds, label in NAMES.items():
        lines.extend(["", "## " + label, "",
                      "| 规模 | 文件 | 16 线程超时 | 32 线程超时 | 共同配对 | 旧版扩展比 | 新版扩展比 | 新版全部配对扩展比 |",
                      "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"])
        for size in ("6", "7", "8", "9", "10", "all"):
            t = matched[ds, size, "32"]
            row = ["全部" if size == "all" else size + "v", str(int(t["total"]) // 4)]
            for team in ("16", "32"):
                row.append(" → ".join(coverage[ds, size, v, team]["timeout"] for v in ("ref", "work")))
            row.append(t["paired"])
            for v, cohort in (("ref", "common"), ("work", "common"), ("work", "within")):
                r = scaling[ds, size, v, cohort]
                row.append(f'{float(r["ms_ratio"]):.3f}×' if r["ms_ratio"] else "—")
            lines.append("| " + " | ".join(row) + " |")
    (dest / "SIZES.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("dest", type=Path)
    render(parser.parse_args().dest)
