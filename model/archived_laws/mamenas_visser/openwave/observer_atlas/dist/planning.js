(() => {
  const checklist = document.querySelector("#checklist");
  if (!checklist || checklist.dataset.held !== "false") return;

  const checks = [...checklist.querySelectorAll('input[type="checkbox"]:not(:disabled)')];
  const progress = checklist.querySelector("output");
  const storageKey = "mv-atlas-checklist:" + checklist.dataset.route;

  try {
    const saved = JSON.parse(localStorage.getItem(storageKey) || "[]");
    if (Array.isArray(saved)) {
      for (const check of checks) check.checked = check.defaultChecked || saved.includes(check.value);
    }
  } catch {
    // Checks remain usable when browser storage is unavailable.
  }

  function updateProgress() {
    const checked = checks.filter(check => check.checked).map(check => check.value);
    progress.textContent = checked.length + " of " + checks.length + " checked";
    return checked;
  }

  updateProgress();
  progress.hidden = false;
  checklist.addEventListener("change", () => {
    const checked = updateProgress();
    try {
      localStorage.setItem(storageKey, JSON.stringify(checked));
    } catch {
      // Keep the current checks visible.
    }
  });
})();
