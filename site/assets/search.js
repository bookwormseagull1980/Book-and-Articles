"use strict";
const researchDiagram = document.getElementById("research-map");
if (researchDiagram) {
  const areas = [...document.querySelectorAll('map[name="research-navigation"] area')];
  const resizeMap = () => {
    if (!researchDiagram.naturalWidth) return;
    const scale = researchDiagram.clientWidth / researchDiagram.naturalWidth;
    for (const area of areas) {
      area.coords = area.dataset.coords.split(",").map(value => Math.round(Number(value) * scale)).join(",");
    }
  };
  researchDiagram.addEventListener("load", resizeMap);
  new ResizeObserver(resizeMap).observe(researchDiagram);
  resizeMap();
}
const search = document.getElementById("paper-search");
if (search) {
  const rows = [...document.querySelectorAll(".paper-row")];
  const status = document.getElementById("search-status");
  const normalize = value => value.normalize("NFKC").toLowerCase().replace(/[–‑−]/g, "-");
  const acronyms = new Set(["ym", "grh", "rh", "pnp"]);
  const filterPapers = () => {
    const terms = normalize(search.value).trim().split(/\s+/).filter(Boolean);
    let count = 0;
    for (const row of rows) {
      const haystack = normalize(row.dataset.search);
      row.hidden = !terms.every(term => acronyms.has(term)
        ? new RegExp("\\b" + term + "\\b").test(haystack)
        : haystack.includes(term));
      if (!row.hidden) count += 1;
    }
    status.textContent = count === 0 ? "No matching papers" : count + (count === 1 ? " paper" : " papers");
  };
  search.addEventListener("input", filterPapers);
  search.value = new URLSearchParams(location.search).get("q") || "";
  filterPapers();
}
