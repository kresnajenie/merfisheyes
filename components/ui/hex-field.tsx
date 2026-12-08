"use client";

import { useState } from "react";

import { parseHex } from "@/lib/utils/hex-color";

/**
 * A colour as hex text beside a swatch: to copy, and to type or paste into.
 * A whole hex (`#rrggbb`, `rrggbb` or `#rgb`) takes effect as soon as it is one.
 */
export function HexField({
  value,
  onChange,
  label,
  className = "",
}: {
  value: string;
  onChange: (hex: string) => void;
  label: string;
  className?: string;
}) {
  // What is being typed, until the field is left
  const [draft, setDraft] = useState<string | null>(null);
  const invalid = draft !== null && !parseHex(draft);

  return (
    <input
      aria-invalid={invalid}
      aria-label={label}
      className={`w-[4.75rem] rounded bg-black/30 px-1 py-0.5 font-mono text-xs outline-none ring-1 ${invalid ? "ring-danger" : "ring-white/10 focus:ring-white/40"} ${className}`}
      spellCheck={false}
      type="text"
      value={draft ?? value}
      onBlur={() => setDraft(null)}
      onChange={(e) => {
        const parsed = parseHex(e.target.value);

        setDraft(e.target.value);
        if (parsed) onChange(parsed);
      }}
      onFocus={(e) => e.target.select()}
    />
  );
}
