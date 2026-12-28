"""Regenerate the two placement probes from the original benchmark source."""
from pathlib import Path
import subprocess
def apply(src,dst,patch):
    Path(dst+'.cpp').write_bytes(Path(src+'.cpp').read_bytes())
    subprocess.run(['patch','--batch',dst+'.cpp'],input=patch,text=True,check=True)
apply('base','view',r'''--- base.cpp
+++ view.cpp
@@ -968,13 +968,37 @@
     }
 };

+struct ReadRows {
+    const Graph &data;
+    const size_t stride;
+    const uint *offsets, *targets, *edge_labels;
+    const uint32_t *masks;
+    bool by_label;
+    bool grouped() const { return by_label; }
+    ReadRows(const Rows &r) : data(r.data), stride(r.stride), offsets(r.offsets.get()),
+        targets(r.targets.get()), edge_labels(r.edge_labels.get()), masks(r.masks.get()), by_label(r.grouped()) {}
+    std::span<const uint> neighbors(uint v, uint label) const {
+        auto off = offsets + stride * v + label;
+        return {targets + off[0], off[1] - off[0]};
+    }
+    std::span<const uint> range(uint v, uint label) const {
+        if (!grouped())
+            label = 0;
+        if (label >= stride - 1)
+            return {};
+        return neighbors(v, label);
+    }
+    // ptr always refers to an element of a range returned above.
+    uint edgeLabel(const uint *ptr) const { return edge_labels ? edge_labels[ptr - targets] : 0; }
+};
+
 struct Probe {
     Helpers *pool = nullptr;
     size_t home = 0;
     unsigned level = 0;
     bool borrower = false;
     size_t work = 0;
-    const Rows &rows;
+    ReadRows rows;
     const std::vector<Plan> &plans;
     const size_t cap;
     const std::vector<Directions> &routes;
@@ -1021,7 +1045,7 @@
     bool inHub(uint u, uint v, uint label) const {
         auto &h = hubs[(u + 5 * label) % hubs.size()];
         if (h.vertex != u || h.label != label) {
-            const auto *off = rows.offsets.get() + u * rows.stride + label;
+            const auto *off = rows.offsets + u * rows.stride + label;
             size_t n = off[1] - off[0];
             for (uint p = head[u]; p != none; p = links[p].next)
                 n += links[p].label == label;
@@ -1280,7 +1304,7 @@
             if (step.finish && candidates.size() >= 16 && plan.back().back.front().parent == d) {
                 while (candidates.size() >= 16) {
                     for (uint w : candidates.subspan(8, 8)) {
-                        __builtin_prefetch(rows.offsets.get() + rows.stride * w);
+                        __builtin_prefetch(rows.offsets + rows.stride * w);
                         __builtin_prefetch(head + w);
                     }
                     for (const uint &v : candidates.first(8)) {
@@ -1498,7 +1522,7 @@
             if constexpr (D + 1 < len) {
                 if (i + 4 < next.size()) {
                     const auto future = next[i + 4];
-                    __builtin_prefetch(rows.offsets.get() + rows.stride * future + labels[Left ? k + 1 : k - 1]);
+                    __builtin_prefetch(rows.offsets + rows.stride * future + labels[Left ? k + 1 : k - 1]);
                     __builtin_prefetch(head + future);
                 }
             }
''')
apply('view','round',r'''--- view.cpp
+++ round.cpp
@@ -158,12 +158,18 @@
             constexpr size_t step = (2u << 20) / sizeof(uint);
             const size_t blocksA = (stride * vertices + step - 1) / step;
             const size_t blocksB = (used + step - 1) / step;
-#pragma omp parallel for schedule(static, 1) num_threads(threads)
-            for (size_t j = 0; j < blocksA + blocksB; ++j) {
-                if (j < blocksA)
-                    offsets[j * step] = 0;
-                else
-                    targets[(j - blocksA) * step] = 0;
+            // Round-robin huge pages between the two halves of the team.
+#pragma omp parallel num_threads(threads)
+            {
+                const size_t id = omp_get_thread_num(), team = omp_get_num_threads();
+                const size_t half = (team + 1) / 2;
+                const size_t start = id < half ? id * 2 : (id - half) * 2 + 1;
+                for (size_t j = start; j < blocksA + blocksB; j += team) {
+                    if (j < blocksA)
+                        offsets[j * step] = 0;
+                    else
+                        targets[(j - blocksA) * step] = 0;
+                }
             }
         }
         if (query.NumELabels() > 1 || data.NumELabels() > 1 ||
''')
