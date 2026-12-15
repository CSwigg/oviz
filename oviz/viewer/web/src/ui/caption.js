// Marks in a view's caption, as the presenter draws them.
//
// A caption may colour words like the layer they name, "{dust|the dust}",
// and set words in italics, "_Gaia_". An underscore inside a word is left
// alone (NGC_3293), as is a brace that names nothing.

const CAPTION_MARK = /\{([a-z][a-z0-9-]*)\|([^}]*)\}|(^|[^\w])_([^_\n]+)_(?![\w])/gi;

/**
 * A caption as parts in order: { text } for plain words, { text, word }
 * for words in the colour named `word`, { text, italic: true } for italics.
 */
export function captionParts(caption) {
  const text = String(caption || "");
  const parts = [];
  let at = 0;
  for (const m of text.matchAll(CAPTION_MARK)) {
    const start = m.index + (m[1] ? 0 : m[3].length);
    if (start > at) parts.push({ text: text.slice(at, start) });
    parts.push(m[1] ? { text: m[2], word: m[1] } : { text: m[4], italic: true });
    at = m.index + m[0].length;
  }
  if (at < text.length) parts.push({ text: text.slice(at) });
  return parts;
}

/** A caption without its marks. */
export function plainCaption(caption) {
  return captionParts(caption).map((p) => p.text).join("");
}
