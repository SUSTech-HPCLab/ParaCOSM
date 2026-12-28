"""Post-freeze checks of calibration overhead and the acceptance margin."""

from pathlib import Path

s = Path("switch.cpp").read_text()
old = "choice.store(sum[1].load(relaxed) * 11 < sum[0].load(relaxed) * 10, relaxed);"
assert s.count(old) == 1
for tag, rule in [
    ("mute", "false"),
    ("margin", "sum[1].load(relaxed) * 5 < sum[0].load(relaxed) * 4"),
    ("strict", "sum[1].load(relaxed) * 3 < sum[0].load(relaxed) * 2"),
]:
    Path(tag + ".cpp").write_text(s.replace(old, "choice.store(" + rule + ", relaxed);"))
