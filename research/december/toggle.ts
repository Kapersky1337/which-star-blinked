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

const film = document.querySelector<HTMLDialogElement>('#film')
const watch = document.querySelector<HTMLButtonElement>('#watch')
const clip = film?.querySelector('video')
if (film && watch && clip) {
  watch.addEventListener('click', () => {
    if (typeof film.showModal !== 'function') {
      location.href = clip.src
      return
    }
    film.showModal()
    clip.play().catch(() => clip.focus())
  })
  film.addEventListener('close', () => clip.pause())
}
document.querySelector('#share-clip')?.addEventListener('click', async () => {
  const url = 'https://kapersky1337.github.io/which-star-blinked/december.html'
  const status = document.querySelector('#copy-state')
  if (!status) return
  if (navigator.share) {
    try {
      await navigator.share({url, title: 'Two dips. The same four pixels.', text: 'Can you test a stellar eclipse prediction on January 3? See the December telescope data.'})
      return
    } catch (error) {
      if (error instanceof DOMException && error.name === 'AbortError') return
    }
  }
  try {
    await navigator.clipboard.writeText(url)
    status.textContent = 'Link copied.'
  } catch {
    status.textContent = url
  }
})
