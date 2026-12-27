const flagBox = document.querySelector<HTMLInputElement>('#flagged')
const kept = document.querySelector<HTMLElement>('#kept')
const filtered = document.querySelector<HTMLElement>('#filtered')
const statusText = document.querySelector<HTMLElement>('#result')
if (flagBox && filtered && kept && statusText) {
  const applySelection = () => {
    const showAll = flagBox.checked
    kept.hidden = !showAll
    filtered.hidden = showAll
    statusText.textContent = showAll
      ? 'All 61 frames per window. More background fluctuations elsewhere can mimic dips.'
      : 'Only frames with quality zero. The closest frame to the second prediction is flagged.'
  }
  flagBox.addEventListener('change', applySelection)
  window.addEventListener('pageshow', applySelection)
  applySelection()
}
