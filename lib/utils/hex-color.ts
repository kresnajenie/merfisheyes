/** `#rrggbb`, lower case, from `#rgb`, `rgb`, `#rrggbb` or `rrggbb`; else null. */
export function parseHex(text: string): string | null {
  const m = /^#?([0-9a-f]{3}|[0-9a-f]{6})$/i.exec(text.trim());

  if (!m) return null;
  const h = m[1].toLowerCase();

  return `#${h.length === 3 ? [...h].map((c) => c + c).join("") : h}`;
}

export interface ParsedColorMap {
  /** name -> `#rrggbb`, in the order written. */
  colors: Record<string, string>;
  /** Names whose value is not a hex colour. */
  invalid: string[];
}

/**
 * A pasted mapping of names to hex colours: JSON, or a Python dict as it
 * prints (single quotes, a trailing comma). Null when it is neither.
 */
export function parseColorMap(text: string): ParsedColorMap | null {
  const source = text.trim();
  let value: unknown;

  try {
    value = JSON.parse(source);
  } catch {
    try {
      value = JSON.parse(
        source
          // 'single quoted' -> "double quoted", leaving "double quoted" alone
          .replace(
            /"(?:[^"\\]|\\.)*"|'((?:[^'\\]|\\.)*)'/g,
            (whole, inner: string | undefined) =>
              inner === undefined
                ? whole
                : JSON.stringify(inner.replace(/\\'/g, "'")),
          )
          .replace(/,(\s*})/g, "$1"),
      );
    } catch {
      return null;
    }
  }
  if (!value || typeof value !== "object" || Array.isArray(value)) return null;

  const colors: Record<string, string> = {};
  const invalid: string[] = [];

  for (const [name, raw] of Object.entries(value)) {
    const hex = typeof raw === "string" ? parseHex(raw) : null;

    if (hex) colors[name] = hex;
    else invalid.push(name);
  }

  return { colors, invalid };
}

/** The mapping as text to copy: JSON, one name per line. */
export function formatColorMap(colors: Record<string, string>): string {
  return JSON.stringify(colors, null, 2);
}
