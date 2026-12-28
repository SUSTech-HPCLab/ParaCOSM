"""Additional controls for the consequence of pinning the primary on a large sample."""

from pathlib import Path

s = Path("switch.cpp").read_text()
s = s.replace(
    "void paired(size_t &total, size_t cap, Run run)",
    "void paired(size_t &total, size_t cap, Run run, bool grouped = false)",
)
i = s.index("                    const bool complete = work <= allowance;")
j = s.index("                });", i)
s = s[:j] + s[j:].replace("                });", "                }, true);", 1)
s = s.replace(
    "if (total == cap) {\n                // A truncated",
    "if (!grouped && total == cap) {\n                // A truncated",
)
s = s.replace(
    "if (warmup && other)\n                        allowance = started + 65536;",
    "if (warmup && other)\n                        allowance = started + 4194304;",
)
Path("relax.cpp").write_text(s)
s = s.replace("if (warmup && other)\n                        allowance = started + 4194304;", "")
s = s.replace(
    "std::clamp<int64_t>(ns, 0, 1000000)", "std::clamp<int64_t>(ns, 0, grouped ? 100000000 : 1000000)"
)
s = s.replace(
    "choice.store(sum[1].load(relaxed) * 11 < sum[0].load(relaxed) * 10, relaxed);",
    "choice.store(sum[1].load(relaxed) * (grouped ? 21 : 22) < sum[0].load(relaxed) * 20, relaxed);",
)
Path("wider.cpp").write_text(s)
# Keep role filters and scheduler, restore the old alternating observation strategy.
s = Path("switch.cpp").read_text()
i = s.index("            if (support) {\n                const auto started = work;")
j = s.index("            int choice = trial.choice", i)
s = s[:i] + s[j:]
s = s.replace("if (support.roles || delta.runs)", "if (delta.runs)")
Path("interleave.cpp").write_text(s)
