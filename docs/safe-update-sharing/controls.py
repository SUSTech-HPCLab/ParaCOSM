"""Build single-change controls and extra instrumentation outside the timed binary."""

from pathlib import Path

old = Path("base.cpp").read_text()
new = Path("safe_updates.cpp").read_text()


def restore(s, a, b):
    i = s.index(a)
    j = old.index(a)
    return s[:i] + old[j : old.index(b, j)] + s[s.index(b, i) :]


# Keep the storage layout, DFS and retirement. Restore only forward claims.
fixed = restore(new, "        struct alignas(64) Queue {", "        std::vector<Queue> queues")
fixed = restore(fixed, "            size_t moves = 0;", "            jobs[tid] = done;")
if "std::vector<uint *> seeds;" in fixed:
    fixed = fixed.replace("delta.seeds[lane - 1].get()", "delta.seeds[lane - 1]")
    fixed = fixed.replace("delta.seeds[lane].get()", "delta.seeds[lane]")
Path("fixed.cpp").write_text(fixed)

# Keep sharing and DFS changes. Restore the earlier wakeups and commit path.
separate = restore(new, "    void arrive(int team, int threshold)", "// Estimate reuse")
separate = restore(separate, "    void retire(Domains &domains", "    // Join the two arms")
separate = restore(separate, "            worker.retire(domains", "        Helpers helpers;")
Path("separate.cpp").write_text(separate)

for name, s in [("old", old), ("new", new)]:
    if name == "new":
        s = s.replace("                if (current != lane) {",
                      "                claims[9] += reverse;\n                if (current != lane) {")
        s = s.replace("                        cursor = past;",
                      "                        ++claims[10];\n                        cursor = past;")
        assert s.count("claims[9]") == s.count("claims[10]") == 1
    s = s.replace("struct Probe {", "static thread_local size_t claims[11]{};\nstruct Probe {")
    s = s.replace(
        "            taken += part.size();",
        "            ++claims[part.size()];\n            taken += part.size();",
    )
    s = s.replace(
        "        }\n        Helpers helpers;",
        """            std::fprintf(stderr,"FIN %d %.8f %zu %zu %zu %zu %zu %zu %zu %zu %zu %zu %zu\\n",
                tid,timing[tid].search,done,claims[1],claims[2],claims[3],claims[4],claims[5],claims[6],claims[7],claims[8],claims[9],claims[10]);
        }
        Helpers helpers;""",
    )
    assert s.count("++claims[part.size()]") == s.count("FIN %d") == 1
    Path("diag_" + name + ".cpp").write_text(s)
