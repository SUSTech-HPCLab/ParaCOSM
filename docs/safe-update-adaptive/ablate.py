"""Controls for the paired policy only. Unpaired paths are unchanged."""

from pathlib import Path


def one(source, marker, replacement):
    assert source.count(marker) == 1, marker
    return source.replace(marker, replacement)


s = Path("switch.cpp").read_text()
mark = "        int pick = choice.load(relaxed);"
for variant, value in [("prior", 0), ("other", 1)]:
    # In the fixed-alternative control the per-prefix safety budget still
    # applies to the typed kernel, but a bailout does not choose for future
    # updates. The grouped width order normally only has a training budget.
    code = one(s, mark, f"        int pick = {value};")
    Path(variant + ".cpp").write_text(code)
# Separate the contribution of the support filter from paired sampling.
# Keep constructing the masks to isolate pruning from construction.
code = one(s, "if (support && !(support[v] & step.role))", "if (false)")
code = one(code, "if (support && (!(support[path[0]]", "if (false && (!(support[path[0]]")
Path("nofilter.cpp").write_text(code)
# A controlled stress test for both retry paths.
code = one(s, "started + 65536", "started + 256")
code = one(code, "uint budget = 8192;", "uint budget = 1;")
Path("stress.cpp").write_text(code)
