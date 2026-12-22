---
trigger: glob
globs:
  - "data/*.svg"
  - "docs/index.html"
  - ".github/workflows/pages.yml"
---

# SVG Plots and GitHub Pages Synchronization

- **Valid XML required:** Escape `<` as `&lt;` and `&` as `&amp;` in all SVG `<text>` nodes, and validate every edited or created SVG with `python3 -c 'import xml.etree.ElementTree as ET; ET.parse("data/<plot>.svg")'`.
- **Visual readability:** Check label coordinates so legend entries, annotations, and axis titles do not overlap data curves or each other.
- **Keep Pages in sync:** Whenever a new SVG plot is added under `data/`, copy it into `_site/plots/` in `.github/workflows/pages.yml` and reference it in `docs/index.html`.
