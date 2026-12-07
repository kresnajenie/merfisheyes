"use client";

import { Popover, PopoverContent, PopoverTrigger } from "@heroui/react";
import { useState } from "react";

import { formatColorMap, parseColorMap } from "@/lib/utils/hex-color";

/**
 * A legend's colours as text: copy them out as JSON, or paste a mapping of
 * names to hex colours (JSON or a Python dict) to set many at once.
 *
 * Shown by the legends; each passes `colors` (what it shows now) and
 * `apply`, which writes one colour where that legend keeps it.
 */
export function LegendColorJson({
  colors,
  known,
  apply,
}: {
  /** The colours as they are now, by name: what the box opens with. */
  colors: Record<string, string>;
  /** Every name a pasted colour may go to. */
  known: Iterable<string>;
  /** Write one item's colour. Called once per matched name. */
  apply: (key: string, color: string) => void;
}) {
  const [open, setOpen] = useState(false);
  const [text, setText] = useState("");
  const [note, setNote] = useState<{ ok: boolean; text: string } | null>(null);

  const onApply = () => {
    const parsed = parseColorMap(text);

    if (!parsed) {
      setNote({
        ok: false,
        text: 'Not a mapping. Expected {"name": "#rrggbb", …}',
      });

      return;
    }
    const names = new Set(known);
    const unknown: string[] = [];
    let applied = 0;

    for (const [name, color] of Object.entries(parsed.colors)) {
      if (!names.has(name)) {
        unknown.push(name);
        continue;
      }
      apply(name, color);
      applied++;
    }
    const list = (items: string[]) =>
      items.slice(0, 5).join(", ") + (items.length > 5 ? ", …" : "");
    const parts = [`${applied} set`];

    if (unknown.length > 0)
      parts.push(`${unknown.length} not here: ${list(unknown)}`);
    if (parsed.invalid.length > 0)
      parts.push(
        `${parsed.invalid.length} not a hex colour: ${list(parsed.invalid)}`,
      );
    setNote({
      ok: unknown.length === 0 && parsed.invalid.length === 0,
      text: parts.join(" · "),
    });
  };

  return (
    <Popover
      isOpen={open}
      placement="left"
      onOpenChange={(next) => {
        if (next) {
          setText(formatColorMap(colors));
          setNote(null);
        }
        setOpen(next);
      }}
    >
      <PopoverTrigger>
        <button
          className="rounded-full bg-black/50 px-2 py-0.5 text-[11px] text-white/70 backdrop-blur-md hover:text-white"
          title="Copy these colours as JSON, or paste a mapping of names to hex colours"
          type="button"
        >
          Colours {"{ }"}
        </button>
      </PopoverTrigger>
      <PopoverContent className="glass-panel w-72 p-3">
        <div className="flex w-full flex-col gap-2">
          <textarea
            aria-label="Colours as JSON"
            className="h-48 w-full resize-y rounded-md bg-black/40 p-2 font-mono text-xs text-white outline-none"
            spellCheck={false}
            value={text}
            onChange={(e) => {
              setText(e.target.value);
              setNote(null);
            }}
          />
          {note && (
            <div
              className={`text-xs ${note.ok ? "text-success" : "text-warning"}`}
              role="status"
            >
              {note.text}
            </div>
          )}
          <div className="flex justify-end gap-2 text-xs">
            <button
              className="rounded-full px-3 py-1 text-white/70 hover:bg-white/15 hover:text-white"
              type="button"
              onClick={() => {
                navigator.clipboard?.writeText(text);
                setNote({ ok: true, text: "Copied" });
              }}
            >
              Copy
            </button>
            <button
              className="rounded-full bg-white px-3 py-1 font-medium text-black hover:bg-white/90"
              type="button"
              onClick={onApply}
            >
              Apply
            </button>
          </div>
        </div>
      </PopoverContent>
    </Popover>
  );
}
