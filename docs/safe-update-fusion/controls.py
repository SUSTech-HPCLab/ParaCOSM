"""Build single-change controls and extra instrumentation outside the timed binary."""

from pathlib import Path

old = Path("base.cpp").read_text()
new = Path("safe_updates.cpp").read_text()


def restore(s, a, b):
    i = s.index(a)
    j = old.index(a)
    return s[:i] + old[j : old.index(b, j)] + s[s.index(b, i) :]


# Same leaf fast paths and outer chunk size. Restore only recursive splitting.
fixed = restore(
    new,
    "            const size_t start = work",
    "                for (const uint &v : candidates.first(8)) {\n                    visit(v);\n                    if (total >= cap)\n                        return;\n                }\n                candidates = candidates.subspan(8);\n            }\n        }\n        for (const uint &v : candidates)",
)
fixed = restore(fixed, "    size_t browse(Branches &job)", "        p.offer = &job;")
Path("fixed.cpp").write_text(fixed)

# Restore the independent pass over packed adjacency on every node.
separate = restore(new, "    std::vector<unsigned> nodes;\n", "// A leaf can be counted")
separate = restore(separate, "struct LeafIndex {", "// Borrow the packed adjacency")
separate = restore(
    separate, "        Delta delta(rows.vertices, selected.size());", "        // Bound shared storage"
)
separate = restore(
    separate, "        Domains domains(delta.nodes);", "            if (tid < writers) {"
)
separate = separate.replace(
    "std::clamp(omp_get_num_threads() / 4, 1, 8)", "std::clamp(omp_get_num_threads() / 4, 1, 4)"
)
Path("separate.cpp").write_text(separate)

for name, s in [("old", old), ("new", new)]:
    s = s.replace("struct Probe {", "static thread_local size_t claims[9]{};\nstruct Probe {")
    s = s.replace(
        "            taken += part.size();",
        "            ++claims[part.size()];\n            taken += part.size();",
    )
    s = s.replace(
        "        }\n        Helpers helpers;",
        """            std::fprintf(stderr,"FIN %d %.8f %zu %zu %zu %zu %zu %zu %zu %zu %zu\\n",
                tid,timing[tid].search,done,claims[1],claims[2],claims[3],claims[4],claims[5],claims[6],claims[7],claims[8]);
        }
        Helpers helpers;""",
    )
    assert s.count("++claims[") == s.count("FIN %d") == 1
    Path("diag_" + name + ".cpp").write_text(s)
