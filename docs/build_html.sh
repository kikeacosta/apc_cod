#!/usr/bin/env bash
# Wrap the Claude doc's HTML export into a standalone page in docs/.
# Usage: bash docs/build_html.sh <exported-body.html>
# Image blobs in the export are mapped to local copies in docs/figures/ (table below).
set -euo pipefail
cd "$(dirname "$0")/.."
BODY="$1"; OUT=docs/apc_cod_summary.html
mkdir -p docs/figures

# blob id in the doc  ->  figure file in figures/
MAP="
2fc552d6-b61d apc_cohort.png
5224b93b-4fe3 decomp_cohort.png
2613b155-1ce1 sens_age5_distortion.png
e08d68f2-8121 sens_age5_cohort.png
5ac0cdca-f816 disadv_curves.png
cf2d1dd6-25c6 disadv_map.png
62f35e69-1931 disadv_shares.png
4e6479b6-b286 disadv_le_cost.png
bf8be792-c90b disadv_le_cost_runs.png
a7b50e42-e1f2 who_decomp_cohort.png
# from the boomers-exclusion worktree until its branch is merged; then use who_decomp_cohort_causes.png
d987c8ca-7308 .claude/worktrees/boomers-exclusion-us-db75a1/figures/who_decomp_cohort_causes.png
"

SED_ARGS=()
while read -r blob fig; do
  [ -z "${blob:-}" ] && continue
  case "$blob" in \#*) continue;; esac
  src="figures/$fig"; case "$fig" in */*) src="$fig"; fig=$(basename "$fig");; esac
  cp "$src" docs/figures/
  SED_ARGS+=(-e "s#src=\"blob/$blob\"#src=\"figures/$fig\"#")
done <<< "$MAP"
# Byline: drop the opaque user-mention, keep the date.
SED_ARGS+=(-e 's#<p><time data-atom="date" datetime="\([0-9-]*\)">[^<]*</time> · <span data-atom="mention"[^<]*</span></p>#<p class="byline">\1</p>#')
# Media wrapper some exports use.
SED_ARGS+=(-e 's#<media [^>]*blob="blob/\([^"]*\)"[^>]*/>#<img src="blob/\1">#g')

cat > "$OUT" <<'EOF'
<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Cause-specific APC models of mortality</title>
<link rel="stylesheet" href="https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/katex.min.css">
<script defer src="https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/katex.min.js"></script>
<style>
  body { font-family: Georgia, "Times New Roman", serif; max-width: 860px; margin: 2rem auto; padding: 0 1.25rem; line-height: 1.55; color: #222; }
  h1, h2, h3 { font-family: system-ui, -apple-system, "Segoe UI", sans-serif; line-height: 1.25; }
  h1 { font-size: 1.9rem; } h2 { margin-top: 2.2rem; border-bottom: 1px solid #ddd; padding-bottom: .25rem; }
  table { border-collapse: collapse; margin: 1rem 0; font-size: .92rem; font-family: system-ui, sans-serif; }
  th, td { border: 1px solid #ccc; padding: .35rem .6rem; text-align: left; vertical-align: top; }
  th { background: #f4f4f4; }
  code { font-size: .9em; background: #f4f4f4; padding: .05rem .25rem; border-radius: 3px; }
  pre { background: #fafafa; border: 1px solid #eee; padding: .75rem; overflow-x: auto; }
  img { max-width: 100%; height: auto; display: block; margin: 1rem auto; }
  li > p { margin: .3rem 0; }
  .byline { color: #666; font-family: system-ui, sans-serif; font-size: .9rem; }
</style>
</head>
<body>
EOF
sed "${SED_ARGS[@]}" "$BODY" >> "$OUT"
cat >> "$OUT" <<'EOF'
<script>
document.addEventListener("DOMContentLoaded", function () {
  if (!window.katex) return;
  document.querySelectorAll("code.language-latex").forEach(function (c) {
    var div = document.createElement("div");
    try { katex.render(c.textContent, div, { displayMode: true, throwOnError: false }); c.parentElement.replaceWith(div); } catch (e) {}
  });
});
</script>
</body>
</html>
EOF
left=$(grep -o 'src="blob/[^"]*"' "$OUT" || true)
if [ -n "$left" ]; then echo "Unmapped images (add to MAP):"; echo "$left"; exit 1; fi
echo "Wrote $OUT ($(wc -c < "$OUT") bytes)"
