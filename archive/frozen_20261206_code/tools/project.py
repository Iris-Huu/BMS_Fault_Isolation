"""Read-only project navigation and frozen-file checks; standard library only."""

import argparse
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
MAIN = Path("results/window_diagnosis/main")
HASH_GROUPS = (
    ("source_sha256", "源码"),
    ("input_sha256", "输入"),
    ("archived_evidence_sha256", "历史证据"),
    ("artifact_sha256", "实验产物"),
)


def read_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def guide():
    print("电池诊断项目：只读工作入口")
    print(f"项目目录：{ROOT}")
    print("导航：START_HERE.md")
    print("计算职责：src/README.md")
    print("实验入口：experiments/README.md")
    print("结果与论文图表：results/README.md")
    print("\n查看已有结果：python3 -B tools/project.py status")
    print("核对冻结文件：python3 -B tools/project.py verify")
    print("两个命令都只读取文件，不导入实验模块、不运行实验。")


def status(root):
    folder = root / MAIN
    scores = read_rows(folder / "scores.csv")
    boundaries = read_rows(folder / "predicted_observed_boundary.csv")
    counts = Counter(row["fault"] for row in scores)
    print(f"读取目录：{folder}")
    print(f"评分记录：{len(scores)}；标签计数：{dict(sorted(counts.items()))}")
    print("\n条件\t窗口(s)\t起点数\t预测(Ω)\t观测(Ω)")
    labels = {
        "below_10": "未达10Ω起的通过标准",
        "at_least_1000": "≥1000",
        "uncalibrated": "未标定",
        "no_eligible_windows": "无可用窗口",
        "insufficient_coverage": "起点不足",
        "insufficient_valid_injections": "有效注入不足",
    }
    for row in boundaries:
        values = []
        for prefix in ("predicted", "estimated"):
            state = row[f"{prefix}_status"]
            value = row[f"{prefix}_boundary_ohm"]
            values.append(f"{float(value):g}" if state == "within_grid" and value
                          else labels.get(state, state))
        print(f"{row['temperature_c']}°C {row['cycle']}\t{row['window_s']}\t"
              f"{row['enrolled']}\t{values[0]}\t{values[1]}")
    print("\n以上是已有汇总表的展示，不是重新验算或科学验收。")
    print("观测边界是当前规则的网格结果；未通过不表示物理上不可区分。")
    print("适用范围见 results/window_diagnosis/main/freeze_review.txt。")


def digest(path):
    checksum = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            checksum.update(block)
    return checksum.hexdigest()


def verify(root):
    manifest_path = root / MAIN / "freeze_manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    failures = 0
    total = 0
    for group, label in HASH_GROUPS:
        entries = manifest[group]
        if not isinstance(entries, dict) or not entries:
            raise ValueError(f"冻结清单缺少有效的 {group}")
        matched = 0
        for name, expected in entries.items():
            path = (root / name).resolve()
            if not path.is_relative_to(root):
                raise ValueError(f"冻结清单路径超出项目：{name}")
            total += 1
            if not path.is_file():
                print(f"缺失：{name}")
                failures += 1
            elif digest(path) != expected:
                print(f"哈希不匹配：{name}")
                failures += 1
            else:
                matched += 1
        print(f"{label}：{matched}/{len(entries)} 匹配")
    print(f"\n共检查 {total} 项，异常 {failures} 项。")
    print("范围仅为冻结清单中的文件；新增导航和本工具不在原冻结清单内。")
    print("文件匹配不等于诊断有效，也不等于重新运行实验通过。")
    return 1 if failures else 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", nargs="?", choices=("guide", "status", "verify"), default="guide")
    parser.add_argument("--project-root", type=Path, default=ROOT,
                        help="project to inspect (default: repository containing this tool)")
    args = parser.parse_args(argv)
    root = args.project_root.resolve()
    try:
        if args.command == "guide":
            guide()
        elif args.command == "status":
            status(root)
        else:
            return verify(root)
    except (OSError, ValueError, KeyError, TypeError, csv.Error) as error:
        print(f"无法完成只读检查：{error}")
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
