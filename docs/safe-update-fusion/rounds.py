import csv
import statistics


def read(filename):
    with open(filename + ".csv") as f:
        return list(csv.DictReader(f))


a = read("distinct100")
groups = {
    "distinct100": a,
    "8v": read("complete8v"),
    "multi_no_leaf": [r for r in a if r["shape"] == "multi" and int(r["min_degree"]) >= 2],
    "fixed_short28": [r for r in a if int(r["short28"])],
    "previous_slow8": [r for r in a if int(r["focus8"])],
}
out = []
for name, folder in [("baseline", "previous/"), ("new", "")]:
    idx = {(r["path"], r["trial"], r["threads"]): r for r in read(folder + "trials")}
    for group, rows in groups.items():
        for trial in ["1", "2", "3"]:
            d = dict(group=group, version=name, trial=trial, n=len(rows))
            for k in [
                "ms",
                "init",
                "search",
                "write",
                "wall_s",
                "pipeline",
                "advances",
                "head_loads",
            ] + ["span_ms"]:
                values = [tuple(float(idx[r["path"], trial, t][k]) for t in ["16", "32"]) for r in rows]
                d[k + "_wins"] = sum(x > y for x, y in values)
                d[k + "_geo"] = statistics.geometric_mean(x / y for x, y in values)
                d[k + "_sum16"] = sum(x for x, y in values)
                d[k + "_sum32"] = sum(y for x, y in values)
                d[k + "_ratio"] = d[k + "_sum16"] / d[k + "_sum32"]
            out.append(d)
with open("rounds.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=out[-1])
    w.writeheader()
    w.writerows(out)
