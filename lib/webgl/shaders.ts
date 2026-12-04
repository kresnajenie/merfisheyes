/**
 * GLSL shaders for point rendering with adaptive sizing
 * (docs/specs/RENDERING.md).
 *
 * Two pairs over one body: the cell cloud carries colour, size and alpha
 * per vertex (every cell differs); a molecule cloud carries position only,
 * with colour, size and alpha as uniforms of its material, so a slider tick
 * changes a uniform and nothing is uploaded.
 *
 * Both implement a smooth-fade distance filter from a world-space anchor
 * (the camera's orbit target / cmd-click recenter point): when
 * uTargetFilterEnabled is on, points fade out over a feather band between
 * uTargetRadius and uTargetRadius + uTargetFeather. Sizes are in CSS
 * pixels: uPixelRatio scales them to the device's.
 */

import { VISUALIZATION_CONFIG } from "@/lib/config/visualization.config";

const FADE = VISUALIZATION_CONFIG.UNSELECTED_FADE;
/** A number as a GLSL float literal. */
const glsl = (n: number) => n.toFixed(4);

const vertexBody = `
    uniform float dotSize;
    uniform float uPixelRatio;
    // 1: dotSize is the cells' real size in world units (Visium spots,
    // bins), drawn at that size on screen; uHalfHeight is the canvas's half
    // height in CSS pixels, which turns world units into pixels
    uniform float uWorldSized;
    uniform float uHalfHeight;
    // 1: draw on the data plane (z = 0), as molecules are in the 2D view,
    // so they sit on their cells, not above them and nearer the camera (#196)
    uniform float uFlatZ;
    uniform vec3 uTargetCenter;
    uniform float uTargetFilterEnabled;
    varying float vTargetDist;

    void main() {
        vec3 pos = vec3(position.xy, position.z * (1.0 - uFlatZ));
        vec4 mvPosition = modelViewMatrix * vec4(pos, 1.0);

        // World-space distance from the orbit target, only when the filter
        // is on: the second matrix multiply is otherwise skipped.
        vTargetDist = 0.0;
        if (uTargetFilterEnabled > 0.5) {
            vec4 worldPos = modelMatrix * vec4(pos, 1.0);
            vTargetDist = distance(worldPos.xyz, uTargetCenter);
        }

        // World-space sizing: dotSize is pre-scaled to account for data extent.
        // projectionMatrix[1][1] = 1/tan(fov/2), dividing by -mvPosition.z gives perspective.
        // Points naturally appear bigger when closer and smaller when farther.
        // A real-size cell keeps its size: expression and selection show in
        // its colour and opacity, not by shrinking it
        float px = (uWorldSized > 0.5 ? uHalfHeight : POINT_SCALE) * dotSize
            * projectionMatrix[1][1] / -mvPosition.z;
        POINT_FADE

        // Cull sub-pixel points — without this they jam at the GPU's 1px floor
        // and pile up as overdraw when zoomed far out. Threshold sets the
        // working distance: working distance scales as 1 / threshold, so 0.025
        // gives 40× the camera range of 1.0 before the cloud goes empty. The
        // SM overlay needs the headroom because its molecules sit in [-1,1]
        // while the cell cloud spans [-cs,cs], so the camera distance at the
        // "whole dataset" zoom level is ~cs and SM points hit sub-pixel first.
        if (px < 0.025) {
            gl_Position = vec4(2.0, 2.0, 2.0, 1.0);
            return;
        }
        // Floor at 1 CSS pixel. Many GPUs already round sub-pixel points up
        // to their 1px minimum, but some draw nothing at all, so the default
        // ~0.1px dots left the canvas empty (issue #147). Points below the
        // cull above still drop out; everything else stays visible.
        // No ceiling of our own: one would stop the larger of two layers
        // growing first, so cells and molecules would drift apart in size as
        // you zoom in (#196). The GPU still caps a point, typically at 1024 px
        // or more
        gl_PointSize = clamp(px, 1.0, 8192.0) * uPixelRatio;

        gl_Position = projectionMatrix * mvPosition;
        // On the plane, molecules tie in depth with the cells, which are
        // drawn after them (transparent) and would hide them: nudge them
        // ahead in depth only, so they stay on top without moving or growing
        gl_Position.z -= uFlatZ * 1e-5 * gl_Position.w;
    }
`;

const fragmentBody = `
    varying float vTargetDist;
    uniform float uTargetRadius;
    uniform float uTargetFeather;
    uniform float uTargetFilterEnabled;
    uniform float uShape; // 0 = circle (clipped + anti-aliased), 1 = square (full quad)

    void main() {
        // Shape: circles clip outside r=0.5 and smooth the edge; squares
        // render the full point quad.
        float alpha = POINT_ALPHA;
        if (uShape < 0.5) {
            float dist = length(gl_PointCoord - vec2(0.5, 0.5));
            if (dist > 0.5) {
                discard;
            }
            alpha *= smoothstep(0.5, 0.45, dist);
        }

        // Distance-from-target fade: full alpha inside uTargetRadius,
        // smoothly to 0 across the feather band.
        if (uTargetFilterEnabled > 0.5) {
            float fade = 1.0 - smoothstep(
                uTargetRadius,
                uTargetRadius + uTargetFeather,
                vTargetDist
            );
            alpha *= fade;
            if (alpha < 0.005) discard;
        }

        gl_FragColor = vec4(POINT_COLOR, alpha);
    }
`;

/** The cell cloud: colour, size and alpha per vertex. */
export const vertexShader = `
    attribute float size;
    attribute vec3 color;
    attribute float alpha;
    // A second colour around the cell, rgba; alpha 0 where it has none
    attribute vec4 border;
    uniform float uHomeDistance;
    uniform float uFadeZoom;
    varying vec3 vColor;
    varying float vAlpha;
    varying vec4 vBorder;
${vertexBody
  .replace(
    "void main() {",
    // A negative alpha marks a cell outside the selected cell types
    // (visualization-utils.ts): the same alpha, faded as the view zooms out
    "void main() {\n        vColor = color;\n        vAlpha = abs(alpha);\n        vBorder = border;",
  )
  .replace(
    "POINT_FADE",
    // uHomeDistance: the camera's distance when the whole dataset is in
    // view; 0 where a cloud is not zoomed against one, which fades nothing.
    // uFadeZoom: how many times closer than that the fade is over (1: none)
    `if (alpha < 0.0 && uHomeDistance > 0.0 && uFadeZoom > 1.0) {
            float zoom = uHomeDistance / -mvPosition.z;
            vAlpha *= mix(${glsl(FADE.FAR_ALPHA)}, 1.0, smoothstep(1.0, uFadeZoom, zoom));
        }`,
  )
  .replace("POINT_SCALE", "size")}
`;

export const fragmentShader = `
    varying vec3 vColor;
    varying float vAlpha;
    // The cells' opacity as a whole, over each cell's own alpha: a slider
    // tick changes this and nothing is uploaded
    uniform float uOpacity;
    varying vec4 vBorder;
    // 1 while the cloud has a border attribute (a selection across columns)
    uniform float uBorder;
${fragmentBody
  .replace(
    "void main() {",
    // The outer third of a cell is its border colour, where it has one
    `vec3 cellColor() {
        if (uBorder > 0.5 && vBorder.a > 0.5) {
            vec2 d = abs(gl_PointCoord - vec2(0.5, 0.5));
            float edge = uShape < 0.5 ? length(d) : max(d.x, d.y);
            if (edge > 0.33) return vBorder.rgb;
        }
        return vColor;
    }

    void main() {`,
  )
  .replace("POINT_ALPHA", "vAlpha * uOpacity")
  .replace("POINT_COLOR", "cellColor()")}
`;

/** A molecule cloud: one colour, size and alpha for the whole cloud. */
export const moleculeVertexShader = vertexBody
  .replace("POINT_FADE", "")
  .replace("POINT_SCALE", "1.0");

export const moleculeFragmentShader = `
    uniform vec3 uColor;
    uniform float uAlpha;
${fragmentBody.replace("POINT_ALPHA", "uAlpha").replace("POINT_COLOR", "uColor")}
`;
