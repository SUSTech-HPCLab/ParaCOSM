"""Build a follow-up with the support test dispatched once per root."""

from pathlib import Path


def dispatch(s):
    left = s.index("    void factorLeaves(")
    right = s.index("    size_t browse(", left)
    core = s[left:right]
    for name in ["extend", "expand", "factorLeaves", "foldArm"]:
        core = core.replace(name + "(", name + "<Filtered>(")
        core = core.replace(
            "    void " + name + "<Filtered>(",
            "    template<bool Filtered = false>\n    void " + name + "(",
        )
    core = core.replace("template<bool Simple = false>", "template<bool Simple, bool Filtered>")
    core = core.replace("scan<true>(", "scan<true, Filtered>(").replace(
        "scan(plan,", "scan<false, Filtered>(plan,"
    )
    core = core.replace("if (work > allowance)", "if (Filtered && work > allowance)").replace(
        "if (support && !(support[v] & step.role))", "if (Filtered && !(support[v] & step.role))"
    )
    s = s[:left] + core + s[right:]
    s = s.replace(
        "                extend(plans[index], 2);\n                continue;\n            }\n            auto &trial",
        """                if (support)
                    extend<true>(plans[index], 2);
                else
                    extend<false>(plans[index], 2);
                continue;
            }
            auto &trial""",
    )
    s = s.replace(
        "extend(other ? alternative[index] : plans[index], 2);",
        "extend<true>(other ? alternative[index] : plans[index], 2);",
    )
    a = s.index("            if (job.plan[job.depth].simple)")
    b = s.index("            taken += part.size();", a)
    s = (
        s[:a]
        + """            auto take = [&]<bool Simple>() {
                if (support)
                    scan<Simple, true>(job.plan, job.depth, job.pivot, part, none);
                else
                    scan<Simple, false>(job.plan, job.depth, job.pivot, part, none);
            };
            if (job.plan[job.depth].simple)
                take.template operator()<true>();
            else
                take.template operator()<false>();
"""
        + s[b:]
    )
    assert s.count("extend<true>") == 2
    return s


if __name__ == "__main__":
    src = Path("switch.cpp").read_text()
    Path("dispatch.cpp").write_text(dispatch(src))
