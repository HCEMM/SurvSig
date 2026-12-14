// SVG paths are bundled with the manual. No cohort data is passed to the guide.
function icon(topic) {
  return '<span class="icon" aria-hidden="true"><svg viewBox="0 0 56 56" fill="none" '
    + 'stroke="currentColor" stroke-linecap="round" stroke-linejoin="round" stroke-width="2.6">'
    + topic.icon + '</svg></span>';
}

// Keep copying in the browser so that analysis state and guide navigation stay intact.
function bindCitation(root) {
  const panel = root.querySelector(".citation");
  const reference = panel.querySelector(".reference").textContent;
  const button = panel.querySelector(".copy-reference");
  const label = button.querySelector("span");
  const fallback = panel.querySelector(".copy-manually");
  button.onclick = async () => {
    clearTimeout(button.resetLabel);
    label.textContent = "Copy citation";
    try {
      await navigator.clipboard.writeText(reference);
      fallback.hidden = true;
      label.textContent = "Copied!";
      button.resetLabel = setTimeout(() => { label.textContent = "Copy citation"; }, 2200);
    } catch {
      const field = fallback.querySelector("textarea");
      field.value = reference;
      fallback.hidden = false;
      field.focus();
      field.select();
    }
  };
  return reference;
}
