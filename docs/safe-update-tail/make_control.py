from pathlib import Path

s = Path("safe_updates.cpp").read_text()


def edit(a, b):
    assert s.count(a) == 1
    return s.replace(a, b)


Path("nocopy.cpp").write_text(
    edit(
        "if (indexed && !rows.masks && selected.size() >= 16384",
        "if (false && indexed && !rows.masks && selected.size() >= 16384",
    )
)
Path("oldtail.cpp").write_text(
    edit("level ? 1024u : 4096u", "level ? 512u : 1024u").replace(" ? 4 : 1;", " ? 1 : 1;")
)
