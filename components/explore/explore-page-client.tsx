"use client";

import type {
  CatalogDatasetItem,
  ExploreFilters,
  ExploreApiResponse,
} from "./types";

import { useState, useEffect, useCallback, useRef } from "react";
import { useRouter, useSearchParams } from "next/navigation";
import { useSession } from "next-auth/react";

import { FeaturedDatasets } from "./featured-datasets";
import { CATEGORY_LABELS, ExploreSearchBar } from "./explore-search-bar";
import {
  type ExploreView,
  ExploreDatasetGrid,
  ExploreViewToggle,
} from "./explore-dataset-grid";
import { type ActiveFilter, ExploreFilterChips } from "./explore-filter-chips";
import { FilterPill } from "./filter-pill";
import { IndexSidebar, SidebarGroup } from "./index-sidebar";

import { SearchIcon } from "@/components/icons";
import {
  type SidebarFilters,
  LIST_PARAMS,
  hasSidebar,
  parseSidebar,
  sidebarParams,
} from "@/lib/explore/index-query";

// One page of the explore grid. Exported so other entry points that seed
// ExplorePageClient (e.g. the in-viewer explore modal) fetch exactly one
// page — a mismatched limit renders more cards than the counter claims.
export const PAGE_LIMIT = 20;

// Category filter values (empty string = "All"). Replaces the old tab bar.
const CATEGORY_OPTIONS = ["featured", "bil", "sddb", "community"];

const VIEW_KEY = "explore-view";
const VIEWS: ExploreView[] = ["list", "tile", "dense"];
const LIST_LABELS: Record<keyof typeof LIST_PARAMS, string> = {
  organism: "Organism",
  tissue: "Tissue",
  technology: "Technology",
  disease: "Disease",
  metadataFrom: "Metadata",
};

interface ExplorePageClientProps {
  initialItems: CatalogDatasetItem[];
  initialTotal: number;
  initialFeatured: CatalogDatasetItem[];
  initialFilters: ExploreFilters;
  /**
   * When provided, intercepts dataset card clicks instead of letting the
   * card link/navigate. Used by the in-viewer explore modal to switch into
   * the in-modal detail view (multi-entry / BIL) or directly load
   * single-entry datasets into the right panel.
   */
  onCardClick?: (dataset: CatalogDatasetItem) => void;
  /**
   * When true, skip both reading initial filter state from `?q=...` etc.
   * AND syncing state back into the URL. Used by the modal so opening it
   * on `/viewer/X` doesn't try to push `?q=...` onto the viewer URL or
   * read leftover params from it.
   */
  disableUrlSync?: boolean;
  /**
   * Set by the server page when its initial DB load failed (e.g. a transient
   * DB blip during ISR regeneration), so the initial* props are empty. When
   * true, the client hydrates the full public payload from /api/explore
   * instead of trusting the empty SSR snapshot.
   */
  ssrFailed?: boolean;
}

export function ExplorePageClient({
  initialItems,
  initialTotal,
  initialFeatured,
  initialFilters,
  onCardClick,
  disableUrlSync = false,
  ssrFailed = false,
}: ExplorePageClientProps) {
  const router = useRouter();
  const searchParams = useSearchParams();

  // Admin status is read client-side (not passed as a prop) so the page itself
  // can be statically cached — calling auth() during render would force
  // per-request rendering. Gates the Internal category; the API enforces admin
  // access independently.
  const { data: session } = useSession();
  const isAdmin =
    session?.user?.role === "ADMIN" || session?.user?.role === "SUPER_ADMIN";
  const categoryOptions = isAdmin
    ? [...CATEGORY_OPTIONS, "internal"]
    : CATEGORY_OPTIONS;

  // Initialize state from URL params (skip when URL sync is disabled —
  // otherwise the viewer's own params would bleed into the modal).
  const sp = disableUrlSync ? new URLSearchParams() : searchParams;
  // "" = All; otherwise featured/bil/community/internal.
  const [category, setCategory] = useState((sp.get("tab") || "").toLowerCase());
  const [search, setSearch] = useState(sp.get("q") || "");
  // Debounced mirror of `search`: the input stays bound to `search` for
  // instant typing feedback, but URL sync + fetch use the debounced value so
  // we don't spam the API / history on every keystroke.
  const [debouncedSearch, setDebouncedSearch] = useState(sp.get("q") || "");

  useEffect(() => {
    const t = setTimeout(() => setDebouncedSearch(search), 250);

    return () => clearTimeout(t);
  }, [search]);
  const [species, setSpecies] = useState(sp.get("species") || "");
  const [tissue, setTissue] = useState(sp.get("tissue") || "");
  const [platform, setPlatform] = useState(sp.get("platform") || "");
  const [geneSearch, setGeneSearch] = useState(sp.get("gene") || "");
  // Debounced mirror of `geneSearch` — same contract as `debouncedSearch`:
  // the input stays live, but URL sync + fetches wait out the typing burst.
  const [debouncedGeneSearch, setDebouncedGeneSearch] = useState(
    sp.get("gene") || "",
  );

  useEffect(() => {
    const t = setTimeout(() => setDebouncedGeneSearch(geneSearch), 250);

    return () => clearTimeout(t);
  }, [geneSearch]);
  const [geneChips, setGeneChips] = useState<string[]>(
    sp.get("geneExact")?.split(",").filter(Boolean) || [],
  );
  const initialPage = Number(sp.get("page")) || 1;
  const [page, setPage] = useState(initialPage);
  // The index sidebar's filters (lib/explore/index-query.ts), in the URL by
  // their own names; shown only on the page, not in the in-viewer modal.
  const [sidebar, setSidebar] = useState<SidebarFilters>(() =>
    parseSidebar(sp),
  );
  // How the results are laid out; remembered per browser, not in the link.
  const [view, setView] = useState<ExploreView>("tile");

  useEffect(() => {
    try {
      const saved = localStorage.getItem(VIEW_KEY) as ExploreView | null;

      if (saved && VIEWS.includes(saved)) setView(saved);
    } catch {
      // storage blocked: the default stays
    }
  }, []);
  const pickView = (next: ExploreView) => {
    setView(next);
    try {
      localStorage.setItem(VIEW_KEY, next);
    } catch {
      // storage blocked: the choice lasts for this visit
    }
  };
  // What the index's filters left out ("1,328 datasets record no age …")
  const [notes, setNotes] = useState<string[]>([]);

  // Whether the very first render is the clean default view. The SSR seed is
  // always page 1 of "All", so when the URL asks for a different page/category/
  // filter we must NOT paint that seed (it would flash page 1 before the real
  // data loads) — start empty + loading and let the mount fetch fill in.
  const initialIsDefault =
    !sp.get("tab") &&
    initialPage === 1 &&
    !(
      sp.get("q") ||
      sp.get("species") ||
      sp.get("tissue") ||
      sp.get("platform") ||
      sp.get("gene") ||
      sp.get("geneExact") ||
      hasSidebar(parseSidebar(sp))
    );

  const [items, setItems] = useState(initialIsDefault ? initialItems : []);
  const [total, setTotal] = useState(initialIsDefault ? initialTotal : 0);
  // Featured carousel (shown only on the default "All" view).
  const [featuredItems, setFeaturedItems] = useState(initialFeatured);

  const [filters, setFilters] = useState(initialFilters);
  const [loading, setLoading] = useState(!initialIsDefault);

  const isInitialMount = useRef(true);
  // Snapshot of the filter/category values, so the page-reset effect fires only
  // on a real change — never on mount or a React Strict Mode remount (which
  // would clobber a deep-linked ?page=N back to 1).
  const prevFilterKey = useRef<string | null>(null);

  const hasActiveFilters = Boolean(
    debouncedSearch ||
      species ||
      tissue ||
      platform ||
      debouncedGeneSearch ||
      geneChips.length > 0 ||
      hasSidebar(sidebar),
  );

  // The clean default view (All, no filters, first page) is served straight
  // from the SSR seed — no fetch needed.
  const isDefaultView = category === "" && !hasActiveFilters && page === 1;

  // Sync state to URL (replace, not push, to avoid polluting history)
  useEffect(() => {
    if (disableUrlSync) return;
    // Skip on initial mount to avoid overwriting the URL we just read from
    if (isInitialMount.current) {
      isInitialMount.current = false;

      return;
    }

    const params = new URLSearchParams();

    if (category) params.set("tab", category);
    if (debouncedSearch) params.set("q", debouncedSearch);
    if (species) params.set("species", species);
    if (tissue) params.set("tissue", tissue);
    if (platform) params.set("platform", platform);
    if (debouncedGeneSearch) params.set("gene", debouncedGeneSearch);
    if (geneChips.length > 0) params.set("geneExact", geneChips.join(","));
    for (const [k, v] of sidebarParams(sidebar)) params.append(k, v);
    if (page > 1) params.set("page", String(page));

    const qs = params.toString();

    router.replace(`/explore${qs ? `?${qs}` : ""}`, { scroll: false });
  }, [
    category,
    debouncedSearch,
    species,
    tissue,
    platform,
    debouncedGeneSearch,
    geneChips,
    sidebar,
    page,
    router,
    disableUrlSync,
  ]);

  // In-flight list request — aborted when a newer one starts, so a slow stale
  // response can never overwrite fresher results (type "nt" → "ntrk" fast and
  // the "nt" query may finish last).
  const fetchAbortRef = useRef<AbortController | null>(null);

  const fetchData = useCallback(async () => {
    fetchAbortRef.current?.abort();
    const controller = new AbortController();

    fetchAbortRef.current = controller;

    setLoading(true);
    const params = new URLSearchParams();

    if (debouncedSearch) params.set("search", debouncedSearch);
    if (species) params.set("species", species);
    if (tissue) params.set("tissue", tissue);
    if (platform) params.set("platform", platform);
    if (debouncedGeneSearch) params.set("genes", debouncedGeneSearch);
    if (geneChips.length > 0) params.set("genesExact", geneChips.join(","));
    for (const [k, v] of sidebarParams(sidebar)) params.append(k, v);
    params.set("page", String(page));
    params.set("limit", String(PAGE_LIMIT));
    if (category) params.set("tab", category);

    try {
      const res = await fetch(`/api/explore?${params}`, {
        signal: controller.signal,
      });
      const data: ExploreApiResponse = await res.json();

      setItems(data.items);
      setTotal(data.total);
      setNotes(data.notes ?? []);
      setLoading(false);
    } catch (err) {
      // Superseded by a newer request — leave state to that request.
      if ((err as Error).name !== "AbortError") setLoading(false);
    }
  }, [
    debouncedSearch,
    species,
    tissue,
    platform,
    debouncedGeneSearch,
    geneChips,
    sidebar,
    page,
    category,
  ]);

  // Recovery path when SSR failed: fetch the full public payload (All grid +
  // featured + filters) in one request so an empty shell fills in.
  const hydrateAll = useCallback(async () => {
    setLoading(true);
    try {
      const res = await fetch(`/api/explore?limit=${PAGE_LIMIT}&include=meta`);
      const data: ExploreApiResponse = await res.json();

      setItems(data.items);
      setTotal(data.total);
      setFeaturedItems(data.featured ?? []);
      if (data.filters) setFilters(data.filters);
    } finally {
      setLoading(false);
    }
  }, []);

  // Load data when filters / category / page change. The clean default view is
  // restored instantly from the SSR seed instead of refetching.
  useEffect(() => {
    if (isDefaultView) {
      if (ssrFailed) {
        hydrateAll();
      } else {
        setItems(initialItems);
        setTotal(initialTotal);
        setNotes([]);
        setLoading(false);
      }

      return;
    }
    fetchData();
  }, [fetchData, isDefaultView, ssrFailed]);

  // Reset page to 1 when filters or category change — but only on a *real*
  // change. Comparing against a snapshot (not a run-count) means mount and
  // Strict Mode remounts don't reset a deep-linked ?page=N.
  useEffect(() => {
    const key = JSON.stringify([
      debouncedSearch,
      species,
      tissue,
      platform,
      debouncedGeneSearch,
      geneChips,
      sidebar,
      category,
    ]);

    if (prevFilterKey.current === null) {
      prevFilterKey.current = key;

      return;
    }
    if (prevFilterKey.current !== key) {
      prevFilterKey.current = key;
      setPage(1);
    }
  }, [
    debouncedSearch,
    species,
    tissue,
    platform,
    debouncedGeneSearch,
    geneChips,
    sidebar,
    category,
  ]);

  // The in-viewer modal keeps its compact layout: carousel, search bar with
  // filter pills, tiles.
  if (disableUrlSync) {
    return (
      <>
        {category === "" && featuredItems.length > 0 && (
          <div className="mb-8">
            <FeaturedDatasets
              datasets={featuredItems}
              onCardClick={onCardClick}
              onViewAll={() => setCategory("featured")}
            />
          </div>
        )}
        <ExploreSearchBar
          category={category}
          categoryOptions={categoryOptions}
          filters={filters}
          geneChips={geneChips}
          geneSearch={geneSearch}
          platform={platform}
          search={search}
          species={species}
          tissue={tissue}
          onCategoryChange={setCategory}
          onGeneChipsChange={setGeneChips}
          onGeneSearchChange={setGeneSearch}
          onPlatformChange={setPlatform}
          onSearchChange={setSearch}
          onSpeciesChange={setSpecies}
          onTissueChange={setTissue}
        />
        <ExploreDatasetGrid
          datasets={items}
          geneHighlight={geneSearch}
          limit={PAGE_LIMIT}
          loading={loading}
          page={page}
          total={total}
          onCardClick={onCardClick}
          onPageChange={setPage}
        />
      </>
    );
  }

  const clearOther = () => {
    setCategory("");
    setSpecies("");
    setTissue("");
    setPlatform("");
    setGeneSearch("");
    setGeneChips([]);
  };
  const addGeneChips = () => {
    // Each comma/space-separated term becomes its own exact chip
    // ("ntrk2, bdnf" ⏎ → [Ntrk2] [Bdnf]); chips are AND'd.
    const terms = geneSearch.split(/[,\s]+/).filter(Boolean);
    const fresh = terms.filter(
      (t, i) =>
        terms.findIndex((x) => x.toLowerCase() === t.toLowerCase()) === i &&
        !geneChips.some((g) => g.toLowerCase() === t.toLowerCase()),
    );

    if (fresh.length > 0) setGeneChips([...geneChips, ...fresh]);
    setGeneSearch("");
  };

  // Every filter in force, each removable where the results are. A value the
  // sidebar no longer offers (an old link's species) can still be cleared here.
  const chips = [
    category && {
      key: "source",
      label: "Source",
      value: CATEGORY_LABELS[category] ?? category,
      onClear: () => setCategory(""),
    },
    species && {
      key: "species",
      label: "Species",
      value: species,
      onClear: () => setSpecies(""),
    },
    tissue && {
      key: "tissue",
      label: "Tissue",
      value: tissue,
      onClear: () => setTissue(""),
    },
    platform && {
      key: "platform",
      label: "Platform",
      value: platform,
      onClear: () => setPlatform(""),
    },
    geneSearch && {
      key: "gene",
      label: "Gene name has",
      value: geneSearch,
      onClear: () => setGeneSearch(""),
    },
    ...geneChips.map((g) => ({
      key: `gene:${g}`,
      label: "Gene",
      value: g,
      onClear: () => setGeneChips(geneChips.filter((x) => x !== g)),
    })),
    ...(Object.keys(LIST_PARAMS) as (keyof typeof LIST_PARAMS)[]).flatMap((k) =>
      (sidebar[k] ?? []).map((v) => ({
        key: `${k}:${v}`,
        label: LIST_LABELS[k],
        value: v,
        onClear: () => {
          const rest = (sidebar[k] ?? []).filter((x) => x !== v);

          setSidebar({ ...sidebar, [k]: rest.length ? rest : undefined });
        },
      })),
    ),
    sidebar.sex && {
      key: "sex",
      label: "Sex",
      value: sidebar.sex,
      onClear: () => setSidebar({ ...sidebar, sex: undefined }),
    },
    sidebar.modality && {
      key: "modality",
      label: "Modality",
      value: sidebar.modality,
      onClear: () => setSidebar({ ...sidebar, modality: undefined }),
    },
  ].filter((c): c is ActiveFilter => Boolean(c));

  const geneBox = (
    <>
      <SidebarGroup>Genes</SidebarGroup>
      <input
        aria-label="Genes"
        className="mt-2 w-full rounded-2xl border border-default-200 bg-black/40 px-3 py-2 text-sm outline-none focus:border-primary"
        placeholder="ntrk, bdnf (Enter = exact)"
        value={geneSearch}
        onChange={(e) => setGeneSearch(e.target.value)}
        onKeyDown={(e) => {
          if (e.key !== "Enter") return;
          e.preventDefault();
          addGeneChips();
        }}
      />
    </>
  );

  return (
    <div className="flex flex-col lg:flex-row lg:gap-6">
      <IndexSidebar
        fallback={
          <>
            {geneBox}
            <SidebarGroup>Biology</SidebarGroup>
            <div className="mt-2 flex flex-col items-start gap-2">
              {filters.species.length > 0 && (
                <FilterPill
                  label="Species"
                  options={filters.species}
                  value={species}
                  onChange={setSpecies}
                />
              )}
              {filters.tissues.length > 0 && (
                <FilterPill
                  label="Tissue"
                  options={filters.tissues}
                  value={tissue}
                  onChange={setTissue}
                />
              )}
            </div>
            {filters.platforms.length > 0 && (
              <>
                <SidebarGroup>Data</SidebarGroup>
                <div className="mt-2 flex flex-col items-start gap-2">
                  <FilterPill
                    label="Platform"
                    options={filters.platforms}
                    value={platform}
                    onChange={setPlatform}
                  />
                </div>
              </>
            )}
          </>
        }
        otherActive={chips.length > 0}
        top={
          <>
            <SidebarGroup>Source</SidebarGroup>
            <div className="mt-1 flex flex-col pb-3">
              {["", ...categoryOptions].map((c) => (
                <label
                  key={c || "all"}
                  className="flex min-h-8 cursor-pointer items-center gap-2 text-sm"
                >
                  <input
                    checked={category === c}
                    className="h-4 w-4 accent-[hsl(var(--heroui-primary))]"
                    name="explore-source"
                    type="radio"
                    onChange={() => setCategory(c)}
                  />
                  <span className={category === c && c ? "font-semibold" : ""}>
                    {c ? (CATEGORY_LABELS[c] ?? c) : "All"}
                  </span>
                </label>
              ))}
            </div>
          </>
        }
        value={sidebar}
        onChange={setSidebar}
        onClearOther={clearOther}
      />
      <div className="flex-1 min-w-0">
        <div className="glass mb-4 flex items-center gap-3 rounded-full px-5 py-3">
          <SearchIcon className="pointer-events-none flex-shrink-0 text-default-400" />
          <input
            aria-label="Search datasets"
            className="w-full bg-transparent text-sm outline-none placeholder:text-default-400"
            placeholder="Search by title, tissue, technology, BIL code…"
            value={search}
            onChange={(e) => setSearch(e.target.value)}
          />
        </div>

        <ExploreFilterChips filters={chips} />

        {notes.length > 0 && (
          <ul className="m-0 mb-4 flex flex-col gap-1 rounded-medium bg-default-100 px-4 py-3 text-sm text-default-600">
            {notes.map((n) => (
              <li key={n} className="list-none">
                {n}
              </li>
            ))}
          </ul>
        )}

        <ExploreDatasetGrid
          narrow
          datasets={items}
          geneHighlight={geneSearch}
          limit={PAGE_LIMIT}
          loading={loading}
          page={page}
          toolbar={<ExploreViewToggle value={view} onChange={pickView} />}
          total={total}
          view={view}
          onPageChange={setPage}
        />
      </div>
    </div>
  );
}
