"use client";

import type * as THREE from "three";

import { useCallback, useEffect, useRef, useState } from "react";

import { micronsPerPixel } from "@/lib/utils/world-units";

interface ExportBoxState {
  enabled: boolean;
  widthMm: number;
  heightMm: number;
  /** The box's centre in the scene's coordinates (microns); null until it
   * is first shown, when it is put in the middle of the view. */
  center: { x: number; y: number } | null;
}

interface ExportBoxOverlayProps {
  cameraRef: React.RefObject<THREE.PerspectiveCamera | null>;
  rendererRef: React.RefObject<THREE.WebGLRenderer | null>;
  // Matches SpatialScaleBar's loose controlsRef typing (Orbit/Trackball etc.).
  // We only read `.target` off it.
  controlsRef: React.RefObject<any | null>;
  state: ExportBoxState;
  setEnabled: (enabled: boolean) => void;
  setCenter: (center: { x: number; y: number } | null) => void;
  setWidthMm: (mm: number) => void;
  setHeightMm: (mm: number) => void;
  // When false (e.g. 3D view, or coords not in micron-space), nothing renders.
  canShow: boolean;
  /** Whether this panel answers the keys (the main viewer does; a split's
   * right panel keeps to its buttons). */
  shortcuts?: boolean;
}

/** Which edges a handle moves: -1 the left/top one, 1 the right/bottom one. */
const HANDLES: Array<{ dx: -1 | 0 | 1; dy: -1 | 0 | 1; cursor: string }> = [
  { dx: -1, dy: -1, cursor: "nwse-resize" },
  { dx: 0, dy: -1, cursor: "ns-resize" },
  { dx: 1, dy: -1, cursor: "nesw-resize" },
  { dx: 1, dy: 0, cursor: "ew-resize" },
  { dx: 1, dy: 1, cursor: "nwse-resize" },
  { dx: 0, dy: 1, cursor: "ns-resize" },
  { dx: -1, dy: 1, cursor: "nesw-resize" },
  { dx: -1, dy: 0, cursor: "ew-resize" },
];

/** The smallest box a drag can leave, in screen pixels. */
const MIN_PX = 12;

/** Microns to mm, to the micron. */
const toMm = (um: number) => Math.round(um) / 1000;

/** A size that reads well: two significant digits. */
const tidy = (um: number) => Number(um.toPrecision(2));

function isTyping(target: EventTarget | null): boolean {
  const el = target as HTMLElement | null;

  if (!el) return false;

  return (
    el.tagName === "INPUT" ||
    el.tagName === "TEXTAREA" ||
    el.tagName === "SELECT" ||
    el.isContentEditable
  );
}

/**
 * A rectangle of an exact size in mm, laid on the tissue: it stays on the
 * region it frames while the view pans and zooms. It is hollow — the scene
 * inside it is hovered, clicked, panned and zoomed as anywhere else. Drag
 * the grip in its bar to move it, drag an edge or a corner to resize it
 * (Shift keeps its proportions), or type its size. Save or Copy gives what is drawn inside it as a PNG with a scale
 * bar, at the resolution of the screen.
 *
 * Keys, on the main viewer: B shows or hides it; with it shown, ⌘/Ctrl+C
 * copies the image, ⌘/Ctrl+S saves it and F fits it to the view.
 */
export function ExportBoxOverlay({
  cameraRef,
  rendererRef,
  controlsRef,
  state,
  setEnabled,
  setCenter,
  setWidthMm,
  setHeightMm,
  canShow,
  shortcuts = true,
}: ExportBoxOverlayProps) {
  const [status, setStatus] = useState<string | null>(null);
  const boxRef = useRef<HTMLDivElement | null>(null);
  const toolbarRef = useRef<HTMLDivElement | null>(null);
  const stateRef = useRef(state);

  stateRef.current = state;
  const shown = canShow && state.enabled;

  /** Microns per CSS pixel, the canvas, and the view's centre in microns. */
  const view = useCallback(() => {
    const camera = cameraRef.current;
    const renderer = rendererRef.current;

    if (!camera || !renderer) return null;
    const canvas = renderer.domElement;
    const umPerPx = micronsPerPixel(
      camera,
      controlsRef.current,
      canvas.clientHeight,
    );

    if (!(umPerPx > 0)) return null;
    const target = controlsRef.current?.target as THREE.Vector3 | undefined;

    return {
      canvas,
      umPerPx,
      // 2D: the camera looks straight down at its target
      cx: target?.x ?? camera.position.x,
      cy: target?.y ?? camera.position.y,
    };
  }, [cameraRef, rendererRef, controlsRef]);

  /** Put the box in the middle of the view, at half its smaller side. */
  const fitToView = useCallback(() => {
    const v = view();

    if (!v) return;
    const side = tidy(
      (Math.min(v.canvas.clientWidth, v.canvas.clientHeight) / 2) * v.umPerPx,
    );

    setWidthMm(toMm(side));
    setHeightMm(toMm(side));
    setCenter({ x: v.cx, y: v.cy });
  }, [view, setWidthMm, setHeightMm, setCenter]);

  // First shown: there is no region yet, so frame the middle of the view
  useEffect(() => {
    if (!shown || state.center) return;
    let frame = 0;
    const place = () => {
      if (view()) fitToView();
      else frame = requestAnimationFrame(place);
    };

    place();

    return () => cancelAnimationFrame(frame);
  }, [shown, state.center, view, fitToView]);

  // Follow the camera: the box is laid out straight on the element each
  // frame, so panning and zooming re-render nothing
  useEffect(() => {
    if (!shown) return;
    let frame = 0;
    const tick = () => {
      const el = boxRef.current;
      const v = view();
      const s = stateRef.current;

      if (el && v && s.center) {
        const w = (s.widthMm * 1000) / v.umPerPx;
        const h = (s.heightMm * 1000) / v.umPerPx;
        const canvasRect = v.canvas.getBoundingClientRect();
        const parentRect = (
          el.offsetParent as HTMLElement | null
        )?.getBoundingClientRect() ?? { left: 0, top: 0 };
        const top =
          v.canvas.clientHeight / 2 - (s.center.y - v.cy) / v.umPerPx - h / 2;

        el.style.left = `${canvasRect.left - parentRect.left + v.canvas.clientWidth / 2 + (s.center.x - v.cx) / v.umPerPx - w / 2}px`;
        el.style.top = `${canvasRect.top - parentRect.top + top}px`;
        el.style.width = `${w}px`;
        el.style.height = `${h}px`;
        el.style.visibility = "visible";
        // The toolbar sits above the box, or inside it near the top edge
        if (toolbarRef.current)
          toolbarRef.current.style.top = top < 44 ? "6px" : "-38px";
      }
      frame = requestAnimationFrame(tick);
    };

    frame = requestAnimationFrame(tick);

    return () => cancelAnimationFrame(frame);
  }, [shown, view]);

  /** Drag the box (no handle) or one of its edges and corners. */
  const startDrag = (
    e: React.PointerEvent,
    handle: { dx: number; dy: number } | null,
  ) => {
    const v = view();
    const s = stateRef.current;

    if (!v || !s.center || e.button !== 0) return;
    e.preventDefault();
    e.stopPropagation();
    const el = e.currentTarget as HTMLElement;

    el.setPointerCapture(e.pointerId);
    const start = { x: e.clientX, y: e.clientY };
    const w0 = s.widthMm * 1000;
    const h0 = s.heightMm * 1000;
    const c0 = s.center;
    const min = MIN_PX * v.umPerPx;

    const onMove = (ev: PointerEvent) => {
      // Screen y runs down, the scene's y up
      const mx = (ev.clientX - start.x) * v.umPerPx;
      const my = -(ev.clientY - start.y) * v.umPerPx;

      if (!handle) {
        setCenter({ x: c0.x + mx, y: c0.y + my });

        return;
      }
      // The edge opposite the handle stays where it is
      let w = handle.dx ? Math.max(min, w0 + handle.dx * mx) : w0;
      let h = handle.dy ? Math.max(min, h0 - handle.dy * my) : h0;

      if (ev.shiftKey && handle.dx && handle.dy) {
        const scale = Math.max(w / w0, h / h0);

        w = w0 * scale;
        h = h0 * scale;
      }
      w = Math.round(w);
      h = Math.round(h);
      setWidthMm(w / 1000);
      setHeightMm(h / 1000);
      setCenter({
        x: c0.x + (handle.dx * (w - w0)) / 2,
        y: c0.y - (handle.dy * (h - h0)) / 2,
      });
    };
    const onUp = () => {
      el.removeEventListener("pointermove", onMove);
      el.removeEventListener("pointerup", onUp);
      el.removeEventListener("pointercancel", onUp);
    };

    el.addEventListener("pointermove", onMove);
    el.addEventListener("pointerup", onUp);
    el.addEventListener("pointercancel", onUp);
  };

  const exportCroppedBlob = async (): Promise<Blob | null> => {
    const renderer = rendererRef.current;
    const el = boxRef.current;
    const v = view();

    if (!renderer || !el || !v) return null;
    const canvas = renderer.domElement;
    // Compute the box's bounding rect relative to the canvas (CSS px).
    const canvasRect = canvas.getBoundingClientRect();
    const boxRect = el.getBoundingClientRect();
    const cssLeft = boxRect.left - canvasRect.left;
    const cssTop = boxRect.top - canvasRect.top;
    // Renderer is constructed with preserveDrawingBuffer: true, so we can
    // read the GL buffer directly via toBlob.
    const fullBlob: Blob | null = await new Promise((resolve) =>
      canvas.toBlob((b) => resolve(b), "image/png"),
    );

    if (!fullBlob) return null;
    const bitmap = await createImageBitmap(fullBlob);
    // Canvas is rendered at devicePixelRatio × CSS pixels; clamp source rect
    // to the bitmap so we never read outside it.
    const dpr = bitmap.width / canvas.clientWidth;
    const sx = Math.max(0, Math.round(cssLeft * dpr));
    const sy = Math.max(0, Math.round(cssTop * dpr));
    const sw = Math.min(
      bitmap.width - sx,
      Math.max(1, Math.round((cssLeft + boxRect.width) * dpr) - sx),
    );
    const sh = Math.min(
      bitmap.height - sy,
      Math.max(1, Math.round((cssTop + boxRect.height) * dpr) - sy),
    );

    if (sw < 1 || sh < 1) return null;
    const out = document.createElement("canvas");

    out.width = sw;
    out.height = sh;
    const ctx = out.getContext("2d");

    if (!ctx) return null;
    ctx.drawImage(bitmap, sx, sy, sw, sh, 0, 0, sw, sh);

    // A scale bar in the bottom-left corner, so the figure always carries a
    // scale reference.
    drawScaleBarOnCrop(ctx, out.width, out.height, sw, dpr, {
      umPerPx: v.umPerPx,
    });

    return await new Promise<Blob | null>((resolve) =>
      out.toBlob((b) => resolve(b), "image/png"),
    );
  };

  const flashStatus = (msg: string) => {
    setStatus(msg);
    setTimeout(() => setStatus(null), 1800);
  };

  const onSavePng = async () => {
    try {
      const blob = await exportCroppedBlob();

      if (!blob) {
        flashStatus("Nothing in view");

        return;
      }
      const url = URL.createObjectURL(blob);
      const a = document.createElement("a");
      const stamp = new Date().toISOString().slice(0, 19).replace(/[:T]/g, "-");

      a.href = url;
      a.download = `box-${state.widthMm}x${state.heightMm}mm-${stamp}.png`;
      document.body.appendChild(a);
      a.click();
      a.remove();
      URL.revokeObjectURL(url);
      flashStatus("Saved");
    } catch (e) {
      // eslint-disable-next-line no-console
      console.error("Export PNG failed", e);
      flashStatus("Failed");
    }
  };

  const onCopy = async () => {
    try {
      if (!navigator.clipboard || !window.ClipboardItem) {
        flashStatus("Clipboard unsupported");

        return;
      }
      const blob = await exportCroppedBlob();

      if (!blob) {
        flashStatus("Nothing in view");

        return;
      }
      await navigator.clipboard.write([
        new ClipboardItem({ "image/png": blob }),
      ]);
      flashStatus("Copied");
    } catch (e) {
      // eslint-disable-next-line no-console
      console.error("Copy to clipboard failed", e);
      flashStatus("Failed");
    }
  };

  // The keys. Kept in a ref so the listener is bound once.
  const keysRef = useRef<(e: KeyboardEvent) => void>(() => {});

  keysRef.current = (e) => {
    if (!shortcuts || !canShow || isTyping(e.target)) return;
    const key = e.key.toLowerCase();
    const mod = e.metaKey || e.ctrlKey;

    if (!mod && !e.altKey && key === "b") {
      e.preventDefault();
      setEnabled(!state.enabled);

      return;
    }
    if (!state.enabled) return;
    if (!mod && !e.altKey && key === "f") {
      e.preventDefault();
      fitToView();
    } else if (mod && !e.shiftKey && !e.altKey && key === "c") {
      // Selected text is still copied as text
      if (window.getSelection()?.toString()) return;
      e.preventDefault();
      void onCopy();
    } else if (mod && !e.shiftKey && !e.altKey && key === "s") {
      e.preventDefault();
      void onSavePng();
    }
  };
  useEffect(() => {
    const onKey = (e: KeyboardEvent) => keysRef.current(e);

    window.addEventListener("keydown", onKey);

    return () => window.removeEventListener("keydown", onKey);
  }, []);

  if (!shown || !state.center) return null;

  return (
    <div
      ref={boxRef}
      data-export-box
      // Hollow: only its handles and its bar take the pointer, so the scene
      // inside is used as anywhere else
      className="pointer-events-none absolute z-40 border-2 border-yellow-300"
      data-testid="export-box"
      style={{
        // Laid out by the frame loop; hidden until its first pass
        visibility: "hidden",
        boxShadow: "0 0 0 1px rgba(0,0,0,0.4)",
        // No background so the live scene shows through.
      }}
    >
      {HANDLES.map(({ dx, dy, cursor }) => (
        <div
          key={`${dx},${dy}`}
          className="pointer-events-auto absolute h-3 w-3 touch-none rounded-sm border border-black/60 bg-yellow-300"
          data-testid={`export-box-handle-${dx},${dy}`}
          style={{
            left: `calc(${((dx + 1) / 2) * 100}% - 6px)`,
            top: `calc(${((dy + 1) / 2) * 100}% - 6px)`,
            cursor,
          }}
          onPointerDown={(e) => startDrag(e, { dx, dy })}
        />
      ))}

      {/* Floating toolbar — stops pointer events so it doesn't drag. */}
      <div
        ref={toolbarRef}
        className="pointer-events-auto absolute right-0 flex cursor-default items-center gap-1 whitespace-nowrap rounded-md border border-white/15 bg-black/70 px-1.5 py-1 text-[11px] text-white backdrop-blur-sm"
        style={{ top: "-38px" }}
        onPointerDown={(e) => e.stopPropagation()}
      >
        {/* The grip: the one place the box is moved from */}
        <button
          aria-label="Move the export box"
          className="cursor-move touch-none rounded px-1 py-0.5 hover:bg-white/15"
          data-testid="export-box-grip"
          title="Drag to move the box"
          type="button"
          onPointerDown={(e) => startDrag(e, null)}
        >
          <svg
            className="h-3.5 w-3.5"
            fill="none"
            stroke="currentColor"
            strokeLinecap="round"
            strokeLinejoin="round"
            strokeWidth={1.8}
            viewBox="0 0 24 24"
          >
            <path d="M12 3v18M3 12h18M12 3l-3 3M12 3l3 3M12 21l-3-3M12 21l3-3M3 12l3-3M3 12l3 3M21 12l-3-3M21 12l-3 3" />
          </svg>
        </button>
        <SizeField label="Width (mm)" value={state.widthMm} onCommit={setWidthMm} />
        <span className="text-white/50">×</span>
        <SizeField
          label="Height (mm)"
          value={state.heightMm}
          onCommit={setHeightMm}
        />
        <span className="pr-1 text-white/50">mm</span>
        <ToolbarButton label="Fit to view (F)" onClick={fitToView}>
          Fit
        </ToolbarButton>
        <ToolbarButton label="Copy to clipboard (⌘/Ctrl+C)" onClick={onCopy}>
          Copy
        </ToolbarButton>
        <ToolbarButton label="Save PNG (⌘/Ctrl+S)" onClick={onSavePng}>
          Save
        </ToolbarButton>
        <ToolbarButton
          label="Close the export box (B)"
          onClick={() => setEnabled(false)}
        >
          ✕
        </ToolbarButton>
        {status && (
          <span className="pl-1 text-[10px] text-white/80" role="status">
            {status}
          </span>
        )}
      </div>
    </div>
  );
}

function ToolbarButton({
  label,
  onClick,
  children,
}: {
  label: string;
  onClick: () => void;
  children: React.ReactNode;
}) {
  return (
    <button
      aria-label={label}
      className="rounded px-2 py-0.5 hover:bg-white/15"
      title={label}
      type="button"
      onClick={onClick}
    >
      {children}
    </button>
  );
}

/** One side of the box in mm: typed freely, taken on Enter or on leaving. */
function SizeField({
  label,
  value,
  onCommit,
}: {
  label: string;
  value: number;
  onCommit: (mm: number) => void;
}) {
  const [draft, setDraft] = useState<string | null>(null);
  const commit = () => {
    const n = parseFloat(draft ?? "");

    if (Number.isFinite(n) && n > 0) onCommit(n);
    setDraft(null);
  };

  return (
    <input
      aria-label={label}
      className="w-14 rounded bg-white/10 px-1 py-0.5 text-right font-mono outline-none focus:bg-white/20"
      inputMode="decimal"
      type="text"
      value={draft ?? String(value)}
      onBlur={commit}
      onChange={(e) => setDraft(e.target.value)}
      onFocus={(e) => e.target.select()}
      onKeyDown={(e) => {
        if (e.key === "Enter") (e.target as HTMLInputElement).blur();
      }}
    />
  );
}

// Draw a small scale bar on the export crop. Mirrors spatial-scale-bar.tsx's
// "nice number" logic so the bar reads the same units as the live overlay,
// but renders independently inside the cropped image (so figures always
// carry a scale reference regardless of where the user dragged the box).
const NICE_STEPS = [
  0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000,
  20000, 50000,
];

function niceNumber(value: number): number {
  let result = NICE_STEPS[0];
  for (const step of NICE_STEPS) {
    if (step <= value) result = step;
    else break;
  }
  return result;
}

function formatLabel(microns: number): string {
  if (microns >= 1000) {
    const mm = microns / 1000;
    return mm % 1 === 0 ? `${mm} mm` : `${mm.toFixed(1)} mm`;
  }
  if (microns < 1) return `${microns * 1000} nm`;
  return `${microns} μm`;
}

function drawScaleBarOnCrop(
  ctx: CanvasRenderingContext2D,
  outW: number,
  outH: number,
  _sw: number,
  dpr: number,
  args: { umPerPx: number },
) {
  if (!args.umPerPx) return;
  // Target bar ~20% of crop width, in CSS pixels.
  const cssW = outW / dpr;
  const targetPx = Math.min(120, cssW * 0.2);
  const targetMicrons = args.umPerPx * targetPx;
  const niceMicrons = niceNumber(targetMicrons);
  const cssBarW = niceMicrons / args.umPerPx;
  const barW = cssBarW * dpr;
  const pad = 12 * dpr;
  const barH = 2 * dpr;
  const x = pad;
  const y = outH - pad;
  // Shadow then bar
  ctx.fillStyle = "rgba(0,0,0,0.55)";
  ctx.fillRect(x - 1, y - 1, barW + 2, barH + 2);
  ctx.fillStyle = "white";
  ctx.fillRect(x, y, barW, barH);
  // Label
  const fontPx = 11 * dpr;
  ctx.font = `${fontPx}px system-ui, -apple-system, sans-serif`;
  ctx.textBaseline = "bottom";
  const label = formatLabel(niceMicrons);
  const textY = y - 3 * dpr;
  ctx.fillStyle = "rgba(0,0,0,0.7)";
  ctx.fillText(label, x + 1, textY + 1);
  ctx.fillStyle = "white";
  ctx.fillText(label, x, textY);
}
