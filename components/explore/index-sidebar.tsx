"use client";

import type {
  Facet,
  SidebarFacets,
  TissueNode,
} from "@/lib/explore/index-facets";

import { useEffect, useMemo, useRef, useState } from "react";
import { Button } from "@heroui/button";
import {
  Drawer,
  DrawerBody,
  DrawerContent,
  DrawerHeader,
} from "@heroui/drawer";

import {
  type GeneCondition,
  type SidebarFilters,
  hasSidebar,
  sidebarParams,
} from "@/lib/explore/index-query";

/**
 * Explore's filter sidebar (docs/plans/METADATA.md steps 6 and 8): the
 * published index's facets — organism, modality, tissue as a tree, age,
 * technology, images, disease, sex — each value with how many datasets
 * matching the other filters have it. Counts come from /api/explore/facets;
 * while the index search is off nothing renders. The gene filter is the same
 * index's too, but sits in the search row above the grid (GeneFilter).
 */

type Change = (next: SidebarFilters) => void;

const ACCENT = "accent-[hsl(var(--heroui-primary))]";
const SECTION = "flex flex-col gap-0.5 border-t border-default-200 py-2";
const HEADING =
  "m-0 mb-1 text-xs font-semibold uppercase tracking-wider text-default-500";
const ROW = "flex items-start gap-2 py-1 text-sm leading-5 cursor-pointer";
const LINK_BUTTON =
  "self-start text-xs text-primary hover:underline py-1 cursor-pointer bg-transparent border-0 p-0";
const INPUT =
  "h-8 rounded-small bg-default-100 border-0 px-2 text-sm text-foreground";

/** A list longer than this scrolls inside its own box once expanded. */
const SCROLL_AFTER = 15;
/** Body systems shown before "Show all". */
const TOP_SYSTEMS = 6;

const fmt = (n: number) => n.toLocaleString("en-US");

/** Facet counts for `value`, refetched (debounced, the stale one aborted)
 * as it changes; `enabled` false when the index search is off. */
function useFacets(value: SidebarFilters, initialEnabled: boolean) {
  const [facets, setFacets] = useState<SidebarFacets | null>(null);
  // The page says whether the index search is on, so the sidebar is laid out
  // with the first paint instead of after the first answer.
  const [enabled, setEnabled] = useState<boolean | null>(
    initialEnabled ? true : null,
  );
  const [loading, setLoading] = useState(false);
  const qs = sidebarParams(value).toString();
  const first = useRef(true);

  useEffect(() => {
    const controller = new AbortController();
    // Only later changes (a run of clicks) are debounced, not the first load
    const wait = first.current ? 0 : 150;

    first.current = false;
    const t = setTimeout(async () => {
      setLoading(true);
      try {
        const res = await fetch(`/api/explore/facets?${qs}`, {
          signal: controller.signal,
        });

        if (res.status === 404) {
          setEnabled(false);
        } else if (res.ok) {
          setEnabled(true);
          setFacets((await res.json()) as SidebarFacets);
        }
      } catch {
        // superseded or offline: keep the counts in hand
      } finally {
        if (!controller.signal.aborted) setLoading(false);
      }
    }, wait);

    return () => {
      clearTimeout(t);
      controller.abort();
    };
  }, [qs]);

  return { facets, enabled, loading };
}

const toggle = (list: string[] | undefined, v: string) => {
  const s = new Set(list ?? []);

  if (s.has(v)) s.delete(v);
  else s.add(v);

  return s.size ? [...s] : undefined;
};

function Count({ n }: { n: number }) {
  return (
    <span className="shrink-0 text-xs leading-5 text-default-500 tabular-nums">
      {fmt(n)}
    </span>
  );
}

/** A facet as a checkbox list: every value the index holds, a value nothing
 * matching has greyed at 0 but still choosable. The short view lists chosen
 * values, then ones with matches; "Show all" opens the whole list, in the
 * index's order, in a box of its own that scrolls past SCROLL_AFTER rows
 * (with a filter box), so the sidebar keeps its length. */
function Checklist({
  title,
  facet,
  selected,
  onToggle,
  labelOf,
  top = 5,
}: {
  title: string;
  facet?: Facet;
  selected?: string[];
  onToggle: (v: string) => void;
  labelOf?: (v: string, label?: string) => string;
  top?: number;
}) {
  const [all, setAll] = useState(false);
  const [find, setFind] = useState("");
  const values = facet?.values ?? [];
  const chosen = new Set(selected ?? []);
  const missing = [...chosen]
    .filter((v) => !values.some((x) => x.value === v))
    .map((value) => ({ value, count: 0, label: undefined }));
  const list = [...missing, ...values];
  const label = (v: { value: string; label?: string }) =>
    labelOf ? labelOf(v.value, v.label) : (v.label ?? v.value);
  const needle = find.trim().toLowerCase();
  const shown = all
    ? needle
      ? list.filter((v) => label(v).toLowerCase().includes(needle))
      : list
    : [
        ...list.filter((v) => chosen.has(v.value)),
        ...list.filter((v) => !chosen.has(v.value) && v.count > 0),
        ...list.filter((v) => !chosen.has(v.value) && v.count === 0),
      ].slice(0, Math.max(top, chosen.size));
  const scrolls = all && list.length > SCROLL_AFTER;

  if (list.length === 0) return null;

  return (
    <section className={SECTION}>
      <h3 className={HEADING}>{title}</h3>
      {scrolls && (
        <input
          aria-label={`Find a ${title.toLowerCase()} value`}
          className={`${INPUT} mb-1`}
          placeholder={`Find in ${fmt(list.length)}…`}
          value={find}
          onChange={(e) => setFind(e.target.value)}
        />
      )}
      <div
        className={
          scrolls
            ? "max-h-[26.25rem] overflow-y-auto overscroll-contain rounded-small border border-default-200 px-2"
            : ""
        }
      >
        {shown.map((v) => (
          <label
            key={v.value}
            className={`${ROW} ${v.count === 0 && !chosen.has(v.value) ? "opacity-50" : ""}`}
          >
            <input
              checked={chosen.has(v.value)}
              className={`mt-0.5 w-4 h-4 shrink-0 ${ACCENT}`}
              type="checkbox"
              onChange={() => onToggle(v.value)}
            />
            <span
              className={`flex-1 min-w-0 break-words ${chosen.has(v.value) ? "font-semibold" : ""}`}
              title={label(v)}
            >
              {label(v)}
            </span>
            <Count n={v.count} />
          </label>
        ))}
        {all && shown.length === 0 && (
          <p className="m-0 py-1 text-xs text-default-500">No match.</p>
        )}
      </div>
      {!all && list.length > shown.length && (
        <button
          className={LINK_BUTTON}
          type="button"
          onClick={() => setAll(true)}
        >
          Show all {fmt(list.length)}
        </button>
      )}
      {all && list.length > top && (
        <button
          className={LINK_BUTTON}
          type="button"
          onClick={() => {
            setAll(false);
            setFind("");
          }}
        >
          Show fewer
        </button>
      )}
    </section>
  );
}

/** A facet chosen one value at a time, as a row of chips; the chosen chip
 * again clears it. */
function ChipFacet({
  title,
  facet,
  selected,
  onPick,
}: {
  title: string;
  facet?: Facet;
  selected?: string;
  onPick: (v: string | undefined) => void;
}) {
  const values = facet?.values ?? [];

  if (values.length === 0 && !selected) return null;
  const list = [
    ...(selected && !values.some((v) => v.value === selected)
      ? [{ value: selected, count: 0 }]
      : []),
    ...values,
  ];

  return (
    <section className={SECTION}>
      <h3 className={HEADING}>{title}</h3>
      <div className="flex flex-wrap gap-1">
        {list.map((v) => {
          const on = selected === v.value;

          return (
            <button
              key={v.value}
              aria-pressed={on}
              className={`inline-flex items-center gap-1 h-7 px-2 rounded-full text-xs border cursor-pointer ${
                on
                  ? "bg-primary text-primary-foreground border-primary font-semibold"
                  : "bg-transparent border-default-300 text-foreground hover:bg-default-100"
              } ${!on && v.count === 0 ? "opacity-50" : ""}`}
              type="button"
              onClick={() => onPick(on ? undefined : v.value)}
            >
              {v.value}
              <span className={`tabular-nums ${on ? "" : "text-default-500"}`}>
                {fmt(v.count)}
              </span>
            </button>
          );
        })}
      </div>
    </section>
  );
}

function Chevron({ open }: { open: boolean }) {
  return (
    <svg
      aria-hidden="true"
      className={`transition-transform ${open ? "rotate-90" : ""}`}
      fill="none"
      height="12"
      stroke="currentColor"
      strokeLinecap="round"
      strokeWidth="2.5"
      viewBox="0 0 24 24"
      width="12"
    >
      <path d="M9 6l6 6-6 6" />
    </svg>
  );
}

const containsChosen = (n: TissueNode, chosen: Set<string>): boolean =>
  chosen.has(n.name) || n.children.some((c) => containsChosen(c, chosen));

/** For a short view: nodes holding a choice, then those with matches, then
 * the rest, each in the index's order (the full view keeps that order). */
const withMatchesFirst = (nodes: TissueNode[], chosen: Set<string>) => [
  ...nodes.filter((n) => containsChosen(n, chosen)),
  ...nodes.filter((n) => !containsChosen(n, chosen) && n.count > 0),
  ...nodes.filter((n) => !containsChosen(n, chosen) && n.count === 0),
];

function TissueBranch({
  node,
  chosen,
  onToggle,
}: {
  node: TissueNode;
  chosen: Set<string>;
  onToggle: (v: string) => void;
}) {
  const [open, setOpen] = useState(() =>
    node.children.some((c) => containsChosen(c, chosen)),
  );
  const [all, setAll] = useState(false);
  const kids = all
    ? node.children
    : withMatchesFirst(node.children, chosen).slice(0, 8);

  return (
    <li className="list-none">
      <div
        className={`flex items-start gap-1 py-1 text-sm leading-5 ${node.count === 0 && !containsChosen(node, chosen) ? "opacity-50" : ""}`}
      >
        {node.children.length > 0 ? (
          <button
            aria-expanded={open}
            aria-label={`${open ? "Collapse" : "Expand"} ${node.name}`}
            className="w-5 h-5 shrink-0 flex items-center justify-center text-default-500 bg-transparent border-0 p-0 cursor-pointer"
            type="button"
            onClick={() => setOpen(!open)}
          >
            <Chevron open={open} />
          </button>
        ) : (
          <span className="w-5 shrink-0" />
        )}
        <label className="flex flex-1 min-w-0 items-start gap-2 cursor-pointer">
          <input
            checked={chosen.has(node.name)}
            className={`mt-0.5 w-4 h-4 shrink-0 ${ACCENT}`}
            type="checkbox"
            onChange={() => onToggle(node.name)}
          />
          <span
            className={`flex-1 min-w-0 break-words ${chosen.has(node.name) ? "font-semibold" : ""}`}
            title={node.name}
          >
            {node.name}
          </span>
          <Count n={node.count} />
        </label>
      </div>
      {open && node.children.length > 0 && (
        <ul className="m-0 pl-3 border-l border-default-200 ml-2.5">
          {kids.map((c) => (
            <TissueBranch
              key={c.name}
              chosen={chosen}
              node={c}
              onToggle={onToggle}
            />
          ))}
          {node.children.length > kids.length && (
            <li className="list-none">
              <button
                className={LINK_BUTTON}
                type="button"
                onClick={() => setAll(true)}
              >
                {node.children.length - kids.length} more inside {node.name}
              </button>
            </li>
          )}
        </ul>
      )}
    </li>
  );
}

function TissueTree({
  tree,
  selected,
  onToggle,
}: {
  tree: TissueNode[];
  selected?: string[];
  onToggle: (v: string) => void;
}) {
  const [all, setAll] = useState(false);
  const chosen = new Set(selected ?? []);

  if (tree.length === 0) return null;
  // The largest systems, and any holding a chosen tissue
  const shown = all
    ? tree
    : withMatchesFirst(tree, chosen).filter(
        (n, i) => i < TOP_SYSTEMS || containsChosen(n, chosen),
      );

  return (
    <section className={SECTION}>
      <h3
        className={HEADING}
        title="Choosing a tissue includes everything inside it"
      >
        Tissue
      </h3>
      <ul className="m-0 p-0">
        {shown.map((n) => (
          <TissueBranch
            key={n.name}
            chosen={chosen}
            node={n}
            onToggle={onToggle}
          />
        ))}
      </ul>
      {tree.length > shown.length && (
        <button
          className={LINK_BUTTON}
          type="button"
          onClick={() => setAll(true)}
        >
          Show all {tree.length} systems
        </button>
      )}
      {all && tree.length > TOP_SYSTEMS && (
        <button
          className={LINK_BUTTON}
          type="button"
          onClick={() => setAll(false)}
        >
          Show fewer
        </button>
      )}
    </section>
  );
}

type Suggest =
  | { state: "idle" }
  | { state: "loading" }
  | { state: "error" }
  | { state: "done"; genes: { symbol: string; count: number }[] };

/** Genes, in the search row above the grid: a box that suggests symbols as
 * you type (a dropdown under it, arrow keys and Enter to pick), each gene
 * measured, or detected in at least a share of cells (one share for all the
 * genes). */
export function GeneFilter({
  value,
  onChange,
}: {
  value: SidebarFilters;
  onChange: Change;
}) {
  const genes = value.genes ?? [];
  const pct = Math.round((genes[0]?.minFraction ?? 0) * 100) || 0;
  const [expressed, setExpressed] = useState(pct > 0);
  const [share, setShare] = useState(pct > 0 ? pct : 5);
  const [text, setText] = useState("");
  const [open, setOpen] = useState(false);
  const [active, setActive] = useState(0);
  const [suggest, setSuggest] = useState<Suggest>({ state: "idle" });
  const scope = useMemo(
    () => sidebarParams({ ...value, genes: undefined }).toString(),
    [value],
  );
  const prefix = text.trim();

  useEffect(() => {
    if (prefix.length < 2) {
      setSuggest({ state: "idle" });

      return;
    }
    setSuggest({ state: "loading" });
    const controller = new AbortController();
    const t = setTimeout(async () => {
      try {
        const res = await fetch(
          `/api/explore/genes?prefix=${encodeURIComponent(prefix)}&${scope}`,
          { signal: controller.signal },
        );

        if (!res.ok) throw new Error(String(res.status));
        const taken = new Set(genes.map((g) => g.gene.toLowerCase()));
        const list = (
          ((await res.json()).genes ?? []) as {
            symbol: string;
            count: number;
          }[]
        )
          .filter((g) => !taken.has(g.symbol.toLowerCase()))
          .slice(0, 10);

        setSuggest({ state: "done", genes: list });
        setActive(0);
      } catch (e) {
        if ((e as Error).name !== "AbortError") setSuggest({ state: "error" });
      }
    }, 150);

    return () => {
      clearTimeout(t);
      controller.abort();
    };
    // genes is read for "taken" only; a pick clears the text anyway
  }, [prefix, scope]);

  const fraction = expressed ? share / 100 : 0;
  const set = (list: GeneCondition[]) =>
    onChange({ ...value, genes: list.length ? list : undefined });
  const add = (symbol: string) => {
    const s = symbol.trim();

    if (s && !genes.some((g) => g.gene.toLowerCase() === s.toLowerCase()))
      set([...genes, { gene: s, minFraction: fraction }]);
    setText("");
    setSuggest({ state: "idle" });
  };
  const setMode = (on: boolean, nextShare = share) => {
    setExpressed(on);
    setShare(nextShare);
    if (genes.length)
      set(genes.map((g) => ({ ...g, minFraction: on ? nextShare / 100 : 0 })));
  };
  const options = suggest.state === "done" ? suggest.genes : [];
  const showMenu = open && prefix.length >= 2 && suggest.state !== "idle";

  return (
    <div className="flex flex-wrap items-center gap-2">
      <div className="relative min-w-40 flex-1">
        <div className="flex min-h-10 flex-wrap items-center gap-1 rounded-medium bg-default-100 px-3 py-0.5">
          {genes.map((g) => (
            <span
              key={g.gene}
              className="inline-flex items-center rounded-small bg-primary text-primary-foreground text-xs font-semibold pl-2"
            >
              {g.gene}
              <button
                aria-label={`Remove ${g.gene}`}
                className="w-5 h-5 flex items-center justify-center bg-transparent border-0 p-0 cursor-pointer text-primary-foreground"
                type="button"
                onClick={() => set(genes.filter((x) => x !== g))}
              >
                ×
              </button>
            </span>
          ))}
          <input
            aria-activedescendant={
              showMenu && options[active]
                ? `sidebar-gene-${options[active].symbol}`
                : undefined
            }
            aria-autocomplete="list"
            aria-controls="sidebar-gene-menu"
            aria-expanded={showMenu}
            aria-label="Gene symbol"
            autoComplete="off"
            className="flex-1 min-w-16 bg-transparent border-0 outline-none text-sm py-1"
            id="sidebar-gene"
            placeholder={genes.length ? "" : "Genes, e.g. Gad2"}
            role="combobox"
            value={text}
            onBlur={() => setOpen(false)}
            onChange={(e) => {
              setText(e.target.value);
              setOpen(true);
            }}
            onFocus={() => setOpen(true)}
            onKeyDown={(e) => {
              if (e.key === "ArrowDown" && options.length) {
                e.preventDefault();
                setOpen(true);
                setActive((a) => (a + 1) % options.length);
              } else if (e.key === "ArrowUp" && options.length) {
                e.preventDefault();
                setActive((a) => (a - 1 + options.length) % options.length);
              } else if (e.key === "Enter") {
                e.preventDefault();
                add(
                  showMenu && options[active] ? options[active].symbol : text,
                );
              } else if (e.key === "Escape") {
                setOpen(false);
              } else if (e.key === "Backspace" && !text && genes.length) {
                set(genes.slice(0, -1));
              }
            }}
          />
        </div>
        {showMenu && (
          <ul
            className="absolute left-0 right-0 top-full z-30 mt-1 m-0 p-1 max-h-72 overflow-y-auto rounded-medium border border-default-200 bg-content1 shadow-medium"
            id="sidebar-gene-menu"
            role="listbox"
          >
            {suggest.state === "loading" && (
              <li className="list-none px-2 py-1.5 text-xs text-default-500">
                Looking up genes…
              </li>
            )}
            {suggest.state === "error" && (
              <li className="list-none px-2 py-1.5 text-xs text-default-500">
                Suggestions could not load. Press Enter to filter by &ldquo;
                {prefix}&rdquo; as typed.
              </li>
            )}
            {suggest.state === "done" && options.length === 0 && (
              <li className="list-none px-2 py-1.5 text-xs text-default-500">
                No measured gene starts with &ldquo;{prefix}&rdquo;.
              </li>
            )}
            {options.map((s, i) => (
              <li
                key={s.symbol}
                aria-selected={i === active}
                className={`list-none flex items-center gap-2 px-2 min-h-7 text-sm rounded-small cursor-pointer ${
                  i === active ? "bg-default-100" : ""
                }`}
                id={`sidebar-gene-${s.symbol}`}
                role="option"
                // mousedown, not click: the input's blur would close the menu
                onMouseDown={(e) => {
                  e.preventDefault();
                  add(s.symbol);
                }}
                onMouseEnter={() => setActive(i)}
              >
                <span className="flex-1 font-semibold">{s.symbol}</span>
                <Count n={s.count} />
              </li>
            ))}
          </ul>
        )}
      </div>
      <div
        aria-label="Gene filter"
        className="grid h-10 shrink-0 grid-cols-2 gap-0.5 rounded-medium bg-default-100 p-1"
        role="radiogroup"
      >
        {[
          ["Measured", false],
          ["Expressed", true],
        ].map(([label, on]) => (
          <button
            key={String(label)}
            aria-checked={expressed === on}
            className={`h-full min-w-0 whitespace-nowrap rounded-small px-3 text-xs border-0 cursor-pointer ${
              expressed === on
                ? "bg-primary text-primary-foreground font-semibold"
                : "bg-transparent"
            }`}
            role="radio"
            type="button"
            onClick={() => setMode(on as boolean)}
          >
            {label}
          </button>
        ))}
      </div>
      {expressed && (
        <label
          className="flex items-center gap-1.5 whitespace-nowrap text-xs"
          title="Known for about 7,100 datasets; the results say how many could not be checked"
        >
          in at least
          <input
            className="w-14 h-7 shrink-0 rounded-small bg-default-100 border-0 px-1.5 text-xs tabular-nums"
            max={100}
            min={1}
            type="number"
            value={share}
            onChange={(e) => {
              const n = Math.min(100, Math.max(1, Number(e.target.value) || 1));

              setMode(true, n);
            }}
          />
          % of cells
        </label>
      )}
    </div>
  );
}

const UNITS = { days: 1, weeks: 7, months: 30.44, years: 365.25 } as const;

type Unit = keyof typeof UNITS;

function AgeFilter({
  value,
  onChange,
}: {
  value: SidebarFilters;
  onChange: Change;
}) {
  const [unit, setUnit] = useState<Unit>("weeks");
  const show = (d?: number) =>
    d === undefined ? "" : String(+(d / UNITS[unit]).toFixed(1));
  const [from, setFrom] = useState(show(value.ageMinDays));
  const [to, setTo] = useState(show(value.ageMaxDays));
  const first = useRef(true);

  useEffect(() => {
    if (first.current) {
      first.current = false;

      return;
    }
    const t = setTimeout(() => {
      const d = (s: string) =>
        s.trim() === "" || !Number.isFinite(Number(s))
          ? undefined
          : Math.round(Number(s) * UNITS[unit]);

      onChange({ ...value, ageMinDays: d(from), ageMaxDays: d(to) });
    }, 400);

    return () => clearTimeout(t);
    // value is read at fire time on purpose: only the inputs re-arm it
  }, [from, to, unit]);

  return (
    <section className={SECTION}>
      <h3 className={HEADING}>Age</h3>
      <div className="grid grid-cols-[1fr_1fr_auto] gap-1">
        <input
          aria-label="Age from"
          className={`${INPUT} min-w-0`}
          inputMode="decimal"
          placeholder="from"
          value={from}
          onChange={(e) => setFrom(e.target.value)}
        />
        <input
          aria-label="Age to"
          className={`${INPUT} min-w-0`}
          inputMode="decimal"
          placeholder="to"
          value={to}
          onChange={(e) => setTo(e.target.value)}
        />
        <select
          aria-label="Age unit"
          className={`${INPUT} px-1`}
          value={unit}
          onChange={(e) => setUnit(e.target.value as Unit)}
        >
          {Object.keys(UNITS).map((u) => (
            <option key={u} value={u}>
              {u}
            </option>
          ))}
        </select>
      </div>
    </section>
  );
}

function SidebarPanel({
  value,
  onChange,
  facets,
  loading,
}: {
  value: SidebarFilters;
  onChange: Change;
  facets: SidebarFacets | null;
  loading: boolean;
}) {
  return (
    <div
      aria-busy={loading}
      className={`flex flex-col ${loading ? "opacity-70" : ""}`}
    >
      <div className="flex items-center justify-between pb-1">
        <h2 className="m-0 text-base font-semibold">Filters</h2>
        {hasSidebar(value) && (
          <button
            className={LINK_BUTTON}
            type="button"
            onClick={() => onChange({})}
          >
            Clear all
          </button>
        )}
      </div>
      {facets?.unknown && (
        <p className="m-0 mb-2 text-xs text-warning">{facets.unknown}</p>
      )}
      <Checklist
        facet={facets?.organism}
        selected={value.organism}
        title="Organism"
        onToggle={(v) =>
          onChange({ ...value, organism: toggle(value.organism, v) })
        }
      />
      <ChipFacet
        facet={facets?.modality}
        selected={value.modality}
        title="Modality"
        onPick={(v) => onChange({ ...value, modality: v })}
      />
      <TissueTree
        selected={value.tissue}
        tree={facets?.tissue.tree ?? []}
        onToggle={(v) =>
          onChange({ ...value, tissue: toggle(value.tissue, v) })
        }
      />
      <AgeFilter value={value} onChange={onChange} />
      <Checklist
        facet={facets?.technology}
        selected={value.technology}
        title="Technology"
        onToggle={(v) =>
          onChange({ ...value, technology: toggle(value.technology, v) })
        }
      />
      <Checklist
        facet={facets?.image}
        selected={value.images}
        title="Images"
        onToggle={(v) =>
          onChange({
            ...value,
            images: toggle(value.images, v) as SidebarFilters["images"],
          })
        }
      />
      <Checklist
        facet={facets?.disease}
        selected={value.disease}
        title="Disease"
        onToggle={(v) =>
          onChange({ ...value, disease: toggle(value.disease, v) })
        }
      />
      <ChipFacet
        facet={facets?.sex}
        selected={value.sex}
        title="Sex"
        onPick={(v) => onChange({ ...value, sex: v as SidebarFilters["sex"] })}
      />
    </div>
  );
}

/**
 * The sidebar beside Explore's grid on wide screens, and a "Filters" button
 * opening the same panel in a drawer on narrow ones. Renders nothing while
 * the index search is off.
 */
export function IndexSidebar({
  value,
  onChange,
  onEnabled,
  initialEnabled = false,
}: {
  value: SidebarFilters;
  onChange: Change;
  /** Told once whether the index search is on (the page lays out for it). */
  onEnabled?: (on: boolean) => void;
  /** The server already knows the index search is on: show at once. */
  initialEnabled?: boolean;
}) {
  const { facets, enabled, loading } = useFacets(value, initialEnabled);
  const [drawer, setDrawer] = useState(false);

  useEffect(() => {
    if (enabled !== null) onEnabled?.(enabled);
  }, [enabled, onEnabled]);

  if (!enabled) return null;
  const panel = (
    <SidebarPanel
      facets={facets}
      loading={loading}
      value={value}
      onChange={onChange}
    />
  );

  return (
    <>
      <aside
        aria-label="Filters"
        className="hidden lg:block w-64 shrink-0 self-start sticky top-20 max-h-[calc(100vh-6rem)] overflow-y-auto pr-2"
      >
        {panel}
      </aside>
      <div className="lg:hidden mb-4">
        <Button size="sm" variant="flat" onPress={() => setDrawer(true)}>
          Filters{hasSidebar(value) ? " (on)" : ""}
        </Button>
        <Drawer
          isOpen={drawer}
          placement="left"
          size="sm"
          onOpenChange={setDrawer}
        >
          <DrawerContent>
            <DrawerHeader className="sr-only">Filters</DrawerHeader>
            <DrawerBody className="py-4">{panel}</DrawerBody>
          </DrawerContent>
        </Drawer>
      </div>
    </>
  );
}
