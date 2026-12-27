from summarize import read, check_log, write, total
from compare import indexed
from pathlib import Path

data = {int(x["id"]): x for x in read("distinct100")}
result = []
for q in indexed:
    log = Path("placement") / f"{q}.log"
    a = check_log(log, data[q], 32)
    assert a["domains"] == 2
    lines = log.read_text().splitlines()

    def values(tag):
        return [list(map(int, x.split()[1:])) for x in lines if x.startswith(tag + " ")]

    built = values("BUILT")
    samples = values("READ")
    assert len(built) == 2 and {b[0] for b in built} == {0, 1}
    assert len(samples) == 32 and {r[0] for r in samples} == set(range(32))
    assert (
        {b[1] for b in built}
        == {r[1] for r in samples}
        == {int(data[q]["node"]), int(data[q]["node"]) + 1}
    )
    assert sum(b[2] for b in built) == 394 and all(b[3] == 403394 for b in built)
    counts = dict(
        zip(("lookups", "hits", "samples", "local", "unknown"), map(sum, zip(*(r[2:] for r in samples))))
    )
    assert (
        0 <= counts["hits"] <= counts["lookups"]
        and counts["local"] + counts["unknown"] <= counts["samples"]
    )
    result.append(
        dict(
            query=data[q]["path"][3:],
            first_node=built[0][1],
            first_blocks=built[0][2],
            second_node=built[1][1],
            second_blocks=built[1][2],
            verified_words=sum(x[3] for x in built),
            **counts,
        )
    )
write("placement", result)
print(
    "PASS full replica checks, verified",
    int(total(result, "verified_words")),
    "words, local pages",
    total(result, "local") / (total(result, "samples") - total(result, "unknown")),
)
