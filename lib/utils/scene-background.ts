/**
 * The viewer's scene background, black or white: a per-browser preference
 * (a figure for print wants white), kept across datasets and reloads.
 */
const KEY = "viewer_white_background";

export function readWhiteBackground(): boolean {
  try {
    return (
      typeof window !== "undefined" && window.localStorage.getItem(KEY) === "1"
    );
  } catch {
    return false;
  }
}

export function writeWhiteBackground(white: boolean): void {
  try {
    if (white) window.localStorage.setItem(KEY, "1");
    else window.localStorage.removeItem(KEY);
  } catch {
    // storage unavailable: the setting lasts for this page only
  }
}
