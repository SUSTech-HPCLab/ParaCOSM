"""An experimental safety valve for unexpectedly expensive post-training anchors."""

from pathlib import Path


def rescue(src):
    code = src.replace(
        "    std::atomic<uint> fallback{0};",
        """    std::atomic<uint> fallback{0};
    std::atomic<uint> rescued{0}, restarted{0};""",
    )
    a = code.index("                    // A depth has a different")
    b = code.index("                });", a)
    code = (
        code[:a]
        + """                    const auto saved = total;
                    auto searchOrder = [&](bool width, size_t limit) {
                        // Memo entries are only valid for this order.
                        total = saved;
                        work = started;
                        validSlots = 0;
                        allowance = limit;
                        extend(width ? alternative[index] : plans[index], 2);
                        const bool complete = work <= allowance;
                        allowance = SIZE_MAX;
                        return complete;
                    };
                    if (warmup)
                        return searchOrder(other, other ? started + 65536 : SIZE_MAX);
                    // Most anchors take this fast path. Give the opposing
                    // order one bounded chance to rescue a long traversal.
                    if (searchOrder(other, started + 65536))
                        return true;
                    if (searchOrder(!other, started + 65536)) {
                        trial.rescued.fetch_add(1, std::memory_order_relaxed);
                        return true;
                    }
                    trial.restarted.fetch_add(1, std::memory_order_relaxed);
                    return searchOrder(other, SIZE_MAX);
"""
        + code[b:]
    )
    code = code.replace(
        "        size_t alternate = 0, trained",
        "        size_t rescued = 0, restarted = 0;\n        size_t alternate = 0, trained",
    )
    code = code.replace(
        "            fallbacks += trials[i].fallback.load();",
        """            fallbacks += trials[i].fallback.load();
            rescued += trials[i].rescued.load();
            restarted += trials[i].restarted.load();""",
    )
    code = code.replace(
        '                  << " trained="',
        '                  << " rescued=" << rescued << " restarted=" << restarted\n                  << " trained="',
    )
    return code


if __name__ == "__main__":
    src = rescue(Path("switch.cpp").read_text())
    Path("rescue.cpp").write_text(src)
    Path("strong.cpp").write_text(src.replace("started + 65536", "started + 4096"))
