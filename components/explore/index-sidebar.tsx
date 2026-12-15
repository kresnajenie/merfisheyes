"use client";

import type {
  Facet,
  SidebarFacets,
  TissueNode,
} from "@/lib/explore/index-facets";

import { type ReactNode, useEffect, useMemo, useRef, useState } from "react";
import { Button } from "@heroui/button";
import {
  Drawer,
  DrawerBody,
  DrawerContent,
  DrawerHeader,
} from "@heroui/drawer";

import { glassPanel } from "@/components/primitives";
import {
  type GeneCondition,
  type SidebarFilters,
  hasSidebar,
  sidebarParams,
} from "@/lib/explore/index-query";

/**
 * Explore's filter sidebar (docs/plans/METADATA.md steps 6 and 8): the
 * published index's facets — organism, tissue as a tree, genes measured or
 * expressed, age, technology, disease, sex, where the metadata comes from —
 * each value with how many datasets matching the other filters have it.
 * Counts come from /api/explore/facets; while that answers 404 (the index
 * search is off) only what the page passes in (`top`, `fallback`) renders.
 */

type Change = (next: SidebarFilters) => void;

const ACCENT = "accent-[hsl(var(--heroui-primary))]";
const HEADING =
  "m-0 text-xs font-semibold uppercase tracking-wider text-default-500";
const LINK_BUTTON =
  "self-start text-sm text-primary hover:underline py-1 cursor-pointer bg-transparent border-0 p-0";

const METADATA_LABELS: Record<string, string> = {
  store: "Checked, in the dataset",
  sddb: "SpatialData-DB's curation",
  explore: "Site text, not checked",
};

const fmt = (n: number) => n.toLocaleString("en-US");

/** A label over a run of facets ("Biology", "Data"). */
export function SidebarGroup({ children }: { children: ReactNode }) {
  return (
    <p className="m-0 mt-4 text-[11px] font-medium uppercase tracking-[0.12em] text-default-400">
      {children}
    </p>
  );
}

/** Facet counts for `value`, refetched (debounced, the stale one aborted)
 * as it changes; `enabled` false when the index search is off. */
function useFacets(value: SidebarFilters) {
  const [facets, setFacets] = useState<SidebarFacets | null>(null);
  const [enabled, setEnabled] = useState<boolean | null>(null);
  const [loading, setLoading] = useState(false);
  const qs = sidebarParams(value).toString();

  useEffect(() => {
    const controller = new AbortController();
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
    }, 150);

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
    <span className="text-xs text-default-500 tabular-nums">{fmt(n)}</span>
  );
}

/** A facet as a checkbox list: the top values, the rest behind "Show more";
 * a chosen value always shows, even at zero. */
function Checklist({
  title,
  facet,
  selected,
  onToggle,
  labelOf,
  top = 6,
}: {
  title: string;
  facet?: Facet;
  selected?: string[];
  onToggle: (v: string) => void;
  labelOf?: (v: string, label?: string) => string;
  top?: number;
}) {
  const [all, setAll] = useState(false);
  const values = facet?.values ?? [];
  const chosen = new Set(selected ?? []);
  const missing = [...chosen]
    .filter((v) => !values.some((x) => x.value === v))
    .map((value) => ({ value, count: 0, label: undefined }));
  const list = [...missing, ...values];
  const shown = all ? list : list.slice(0, Math.max(top, chosen.size));

  if (list.length === 0) return null;

  return (
    <section className="flex flex-col gap-1 border-t border-default-200 py-3">
      <h3 className={HEADING}>{title}</h3>
      {shown.map((v) => (
        <label
          key={v.value}
          className="flex items-center gap-2 min-h-8 text-sm cursor-pointer"
        >
          <input
            checked={chosen.has(v.value)}
            className={`w-4 h-4 ${ACCENT}`}
            type="checkbox"
            onChange={() => onToggle(v.value)}
          />
          <span
            className={`flex-1 ${chosen.has(v.value) ? "font-semibold" : ""}`}
          >
            {labelOf ? labelOf(v.value, v.label) : (v.label ?? v.value)}
          </span>
          <Count n={v.count} />
        </label>
      ))}
      {list.length > shown.length && (
        <button
          className={LINK_BUTTON}
          type="button"
          onClick={() => setAll(true)}
        >
          Show {list.length - shown.length} more
        </button>
      )}
      {all && list.length > top && (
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

function TissueBranch({
  node,
  chosen,
  onToggle,
  depth,
}: {
  node: TissueNode;
  chosen: Set<string>;
  onToggle: (v: string) => void;
  depth: number;
}) {
  const [open, setOpen] = useState(() =>
    node.children.some((c) => containsChosen(c, chosen)),
  );
  const [all, setAll] = useState(false);
  const kids = all ? node.children : node.children.slice(0, 8);

  return (
    <li className="list-none">
      <div className="flex items-center gap-1 min-h-8 text-sm">
        {node.children.length > 0 ? (
          <button
            aria-expanded={open}
            aria-label={`${open ? "Collapse" : "Expand"} ${node.name}`}
            className="w-6 h-6 flex items-center justify-center text-default-500 bg-transparent border-0 p-0 cursor-pointer"
            type="button"
            onClick={() => setOpen(!open)}
          >
            <Chevron open={open} />
          </button>
        ) : (
          <span className="w-6" />
        )}
        <label className="flex flex-1 items-center gap-2 cursor-pointer">
          <input
            checked={chosen.has(node.name)}
            className={`w-4 h-4 ${ACCENT}`}
            type="checkbox"
            onChange={() => onToggle(node.name)}
          />
          <span
            className={`flex-1 ${chosen.has(node.name) ? "font-semibold" : ""}`}
          >
            {node.name}
          </span>
          <Count n={node.count} />
        </label>
      </div>
      {open && node.children.length > 0 && (
        <ul className="m-0 pl-5 border-l border-default-200 ml-3">
          {kids.map((c) => (
            <TissueBranch
              key={c.name}
              chosen={chosen}
              depth={depth + 1}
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
  const chosen = new Set(selected ?? []);

  if (tree.length === 0) return null;

  return (
    <section className="flex flex-col gap-1 border-t border-default-200 py-3">
      <h3 className={HEADING}>Tissue</h3>
      <p className="m-0 text-xs text-default-500">
        Choosing a tissue includes everything inside it.
      </p>
      <ul className="m-0 p-0">
        {tree.map((n) => (
          <TissueBranch
            key={n.name}
            chosen={chosen}
            depth={0}
            node={n}
            onToggle={onToggle}
          />
        ))}
      </ul>
    </section>
  );
}

/** Genes: typed by prefix with suggestions, each measured, or detected in at
 * least a share of cells (one share for all the genes). */
function GeneFilter({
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
  const [suggest, setSuggest] = useState<{ symbol: string; count: number }[]>(
    [],
  );
  const scope = useMemo(
    () => sidebarParams({ ...value, genes: undefined }).toString(),
    [value],
  );

  useEffect(() => {
    const prefix = text.trim();

    if (prefix.length < 2) {
      setSuggest([]);

      return;
    }
    const controller = new AbortController();
    const t = setTimeout(async () => {
      try {
        const res = await fetch(
          `/api/explore/genes?prefix=${encodeURIComponent(prefix)}&${scope}`,
          { signal: controller.signal },
        );

        if (res.ok) setSuggest(((await res.json()).genes ?? []).slice(0, 8));
      } catch {
        // superseded
      }
    }, 150);

    return () => {
      clearTimeout(t);
      controller.abort();
    };
  }, [text, scope]);

  const fraction = expressed ? share / 100 : 0;
  const set = (list: GeneCondition[]) =>
    onChange({ ...value, genes: list.length ? list : undefined });
  const add = (symbol: string) => {
    const s = symbol.trim();

    if (s && !genes.some((g) => g.gene.toLowerCase() === s.toLowerCase()))
      set([...genes, { gene: s, minFraction: fraction }]);
    setText("");
    setSuggest([]);
  };
  const setMode = (on: boolean, nextShare = share) => {
    setExpressed(on);
    setShare(nextShare);
    if (genes.length)
      set(genes.map((g) => ({ ...g, minFraction: on ? nextShare / 100 : 0 })));
  };

  return (
    <section className="flex flex-col gap-2 border-t border-default-200 py-3">
      <h3 className={HEADING}>Genes</h3>
      <label className="text-xs text-default-500" htmlFor="sidebar-gene">
        Type the start of a gene symbol
      </label>
      <div className="flex flex-wrap items-center gap-1 rounded-medium bg-default-100 px-2 py-1 min-h-10">
        {genes.map((g) => (
          <span
            key={g.gene}
            className="inline-flex items-center gap-1 rounded-small bg-primary text-primary-foreground text-xs font-semibold pl-2"
          >
            {g.gene}
            <button
              aria-label={`Remove ${g.gene}`}
              className="w-6 h-6 flex items-center justify-center bg-transparent border-0 p-0 cursor-pointer text-primary-foreground"
              type="button"
              onClick={() => set(genes.filter((x) => x !== g))}
            >
              ×
            </button>
          </span>
        ))}
        <input
          autoComplete="off"
          className="flex-1 min-w-16 bg-transparent border-0 outline-none text-sm py-1"
          id="sidebar-gene"
          placeholder={genes.length ? "" : "e.g. gad"}
          value={text}
          onChange={(e) => setText(e.target.value)}
          onKeyDown={(e) => {
            if (e.key === "Enter") {
              e.preventDefault();
              add(text);
            }
          }}
        />
      </div>
      {suggest.length > 0 && (
        <ul
          aria-label={`Genes starting with ${text.trim()}`}
          className="m-0 p-1 rounded-medium border border-default-200 bg-content1"
        >
          {suggest.map((s) => (
            <li key={s.symbol} className="list-none">
              <button
                className="w-full flex items-center gap-2 px-2 min-h-8 text-sm rounded-small hover:bg-default-100 bg-transparent border-0 cursor-pointer text-left"
                type="button"
                onClick={() => add(s.symbol)}
              >
                <span className="flex-1 font-semibold">{s.symbol}</span>
                <Count n={s.count} />
              </button>
            </li>
          ))}
        </ul>
      )}
      <div
        aria-label="Gene filter"
        className="grid grid-cols-2 gap-1 rounded-medium bg-default-100 p-1"
        role="radiogroup"
      >
        {[
          ["Measured", false],
          ["Expressed", true],
        ].map(([label, on]) => (
          <button
            key={String(label)}
            aria-checked={expressed === on}
            className={`h-8 rounded-small text-sm border-0 cursor-pointer ${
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
        <>
          <div className="flex items-center gap-2 text-sm">
            <label htmlFor="sidebar-share">in at least</label>
            <input
              className="w-16 h-8 rounded-small bg-default-100 border-0 px-2 text-sm tabular-nums"
              id="sidebar-share"
              max={100}
              min={1}
              type="number"
              value={share}
              onChange={(e) => {
                const n = Math.min(
                  100,
                  Math.max(1, Number(e.target.value) || 1),
                );

                setMode(true, n);
              }}
            />
            <span>% of cells</span>
          </div>
          <p className="m-0 text-xs text-default-500">
            Known for about 7,100 datasets; ones that measure a gene but have no
            per-cell counts are left out, and the results say how many.
          </p>
        </>
      )}
    </section>
  );
}

const UNITS = { days: 1, weeks: 7, months: 30.44, years: 365.25 } as const;

type Unit = keyof typeof UNITS;

function AgeFilter({
  value,
  onChange,
  recorded,
}: {
  value: SidebarFilters;
  onChange: Change;
  recorded?: number;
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
    <section className="flex flex-col gap-2 border-t border-default-200 py-3">
      <h3 className={HEADING}>Age</h3>
      <div className="grid grid-cols-3 gap-2 items-end">
        <label className="flex flex-col gap-1 text-xs text-default-500">
          From
          <input
            className="h-9 rounded-small bg-default-100 border-0 px-2 text-sm text-foreground"
            inputMode="decimal"
            value={from}
            onChange={(e) => setFrom(e.target.value)}
          />
        </label>
        <label className="flex flex-col gap-1 text-xs text-default-500">
          To
          <input
            className="h-9 rounded-small bg-default-100 border-0 px-2 text-sm text-foreground"
            inputMode="decimal"
            placeholder="any"
            value={to}
            onChange={(e) => setTo(e.target.value)}
          />
        </label>
        <label className="flex flex-col gap-1 text-xs text-default-500">
          Unit
          <select
            className="h-9 rounded-small bg-default-100 border-0 px-1 text-sm text-foreground"
            value={unit}
            onChange={(e) => setUnit(e.target.value as Unit)}
          >
            {Object.keys(UNITS).map((u) => (
              <option key={u} value={u}>
                {u}
              </option>
            ))}
          </select>
        </label>
      </div>
      {recorded !== undefined && (
        <p className="m-0 text-xs text-default-500">
          {fmt(recorded)} matching datasets record an age; the others are left
          out while an age is set.
        </p>
      )}
    </section>
  );
}

/** A facet chosen one value at a time ("any" or one), with counts. */
function RadioFacet({
  title,
  name,
  facet,
  selected,
  onPick,
}: {
  title: string;
  name: string;
  facet?: Facet;
  selected?: string;
  onPick: (v: string | undefined) => void;
}) {
  const values = facet?.values ?? [];

  if (values.length === 0 && !selected) return null;
  const list = [
    { value: "", count: undefined as number | undefined },
    ...(selected && !values.some((v) => v.value === selected)
      ? [{ value: selected, count: 0 }]
      : []),
    ...values,
  ];

  return (
    <section className="flex flex-col gap-1 border-t border-default-200 py-3">
      <h3 className={HEADING}>{title}</h3>
      {list.map((v) => (
        <label
          key={v.value || "any"}
          className="flex items-center gap-2 min-h-8 text-sm cursor-pointer"
        >
          <input
            checked={(selected ?? "") === v.value}
            className={`w-4 h-4 ${ACCENT}`}
            name={name}
            type="radio"
            onChange={() => onPick(v.value || undefined)}
          />
          <span
            className={`flex-1 ${(selected ?? "") === v.value && v.value ? "font-semibold" : ""}`}
          >
            {v.value || "any"}
          </span>
          {v.count !== undefined && <Count n={v.count} />}
        </label>
      ))}
    </section>
  );
}

function SidebarPanel({
  value,
  onChange,
  facets,
  loading,
  enabled,
  top,
  fallback,
  otherActive,
  onClearOther,
}: {
  value: SidebarFilters;
  onChange: Change;
  facets: SidebarFacets | null;
  loading: boolean;
  enabled: boolean | null;
  top?: ReactNode;
  fallback?: ReactNode;
  otherActive?: boolean;
  onClearOther?: () => void;
}) {
  return (
    <div
      aria-busy={loading}
      className={`flex flex-col ${loading ? "opacity-70" : ""}`}
    >
      <div className="flex items-center justify-between pb-2">
        <h2 className="m-0 text-base font-semibold">Filters</h2>
        {(hasSidebar(value) || otherActive) && (
          <button
            className={LINK_BUTTON}
            type="button"
            onClick={() => {
              onChange({});
              onClearOther?.();
            }}
          >
            Clear all
          </button>
        )}
      </div>
      {top}
      {enabled === false && fallback}
      {enabled && (
        <>
          {facets?.unknown && (
            <p className="m-0 mb-2 text-xs text-warning">{facets.unknown}</p>
          )}
          <GeneFilter value={value} onChange={onChange} />
          <SidebarGroup>Biology</SidebarGroup>
          <Checklist
            facet={facets?.organism}
            selected={value.organism}
            title="Organism"
            onToggle={(v) =>
              onChange({ ...value, organism: toggle(value.organism, v) })
            }
          />
          <TissueTree
            selected={value.tissue}
            tree={facets?.tissue.tree ?? []}
            onToggle={(v) =>
              onChange({ ...value, tissue: toggle(value.tissue, v) })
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
          <RadioFacet
            facet={facets?.sex}
            name="sidebar-sex"
            selected={value.sex}
            title="Sex"
            onPick={(v) =>
              onChange({ ...value, sex: v as SidebarFilters["sex"] })
            }
          />
          <AgeFilter
            recorded={facets?.age.recorded}
            value={value}
            onChange={onChange}
          />
          <SidebarGroup>Data</SidebarGroup>
          <Checklist
            facet={facets?.technology}
            selected={value.technology}
            title="Technology"
            onToggle={(v) =>
              onChange({ ...value, technology: toggle(value.technology, v) })
            }
          />
          <RadioFacet
            facet={facets?.modality}
            name="sidebar-modality"
            selected={value.modality}
            title="Modality"
            onPick={(v) => onChange({ ...value, modality: v })}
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
            facet={facets?.metadataFrom}
            labelOf={(v) => METADATA_LABELS[v] ?? v}
            selected={value.metadataFrom}
            title="Where the metadata comes from"
            onToggle={(v) =>
              onChange({
                ...value,
                metadataFrom: toggle(value.metadataFrom, v),
              })
            }
          />
        </>
      )}
    </div>
  );
}

/**
 * Explore's filter panel: beside the grid on wide screens, and a "Filters"
 * button opening the same panel in a drawer on narrow ones. `top` is drawn
 * first in either case (the source, the gene search); the index's facets
 * follow when the index search is on, `fallback` when it is off.
 */
export function IndexSidebar({
  value,
  onChange,
  onEnabled,
  top,
  fallback,
  otherActive = false,
  onClearOther,
}: {
  value: SidebarFilters;
  onChange: Change;
  /** Told once whether the index search is on (the page lays out for it). */
  onEnabled?: (on: boolean) => void;
  top?: ReactNode;
  fallback?: ReactNode;
  /** A filter outside the index's own is set: "Clear all" shows for it too. */
  otherActive?: boolean;
  onClearOther?: () => void;
}) {
  const { facets, enabled, loading } = useFacets(value);
  const [drawer, setDrawer] = useState(false);

  useEffect(() => {
    if (enabled !== null) onEnabled?.(enabled);
  }, [enabled, onEnabled]);

  const panel = (
    <SidebarPanel
      enabled={enabled}
      facets={facets}
      fallback={fallback}
      loading={loading}
      otherActive={otherActive}
      top={top}
      value={value}
      onChange={onChange}
      onClearOther={onClearOther}
    />
  );

  return (
    <>
      <aside
        aria-label="Filters"
        className={`${glassPanel()} hidden lg:block w-72 shrink-0 self-start sticky top-20 max-h-[calc(100vh-6rem)] overflow-y-auto p-4`}
      >
        {panel}
      </aside>
      <div className="lg:hidden mb-4">
        <Button size="sm" variant="flat" onPress={() => setDrawer(true)}>
          Filters{hasSidebar(value) || otherActive ? " (on)" : ""}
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
