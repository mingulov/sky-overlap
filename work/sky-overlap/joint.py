"""Combine explicitly requested windows with the same query ID. No inferred independence."""
import argparse
from collections import defaultdict
import json
from sky_overlap import match


def join_windows(matches):
    groups = defaultdict(list)
    for row in matches:
        groups[row["query_id"]].append(row)
    for qid, rows in groups.items():
        if len({r["clock"] for r in rows}) != 1:
            raise ValueError(f"{qid}: convert to one declared time frame first")
        if len({(r["target"], r["stream"]) for r in rows}) < 2:
            raise ValueError(f"{qid}: list all requested streams explicitly, at least two")
        covered = all(r["coverage"] == "full" for r in rows)
        yield {"query_id": qid, "all_windows_covered": covered,
               "all_have_event": all(r["count"] > 0 for r in rows) if covered else None,
               "counts": [[r["target"], r["stream"], r["coverage"], r["count"]] for r in rows]}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("index")
    p.add_argument("windows")
    a = p.parse_args()
    for result in join_windows(match(a.index, a.windows, max_ids=0)):
        print(json.dumps(result))
