import * as THREE from "three";
import { OrbitControls } from "three/examples/jsm/controls/OrbitControls.js";
import { TrackballControls } from "three/examples/jsm/controls/TrackballControls.js";

import {
  hooksEnabled,
  markCamera,
  markFrame,
  markMemory,
} from "@/lib/utils/test-hooks";

export interface SceneSetup {
  scene: THREE.Scene;
  camera: THREE.PerspectiveCamera;
  renderer: THREE.WebGLRenderer;
  controls: OrbitControls | TrackballControls;
  animate: () => void;
  dispose: () => void;
  /**
   * Request one more frame. Only meaningful with `idleFps`; call it after
   * mutating anything the scene draws (uniforms, textures, visibility).
   */
  invalidate: () => void;
}

export interface SceneOptions {
  is2D?: boolean;
  cameraPosition?: THREE.Vector3;
  lookAtPosition?: THREE.Vector3;
  near?: number;
  far?: number;
  /**
   * Called every animation frame before the scene is rendered — where a
   * scene ticks its layers (lib/scene/LayerHost.ts).
   */
  onFrame?: (now: number) => void;
  /**
   * Redraw on demand instead of every frame, falling back to this rate when
   * nothing has changed.
   *
   * The default (undefined) keeps the historical behaviour: redraw forever, so
   * a stationary multi-million-point cloud spends the whole GPU budget
   * reproducing an identical image. With this set, a frame is drawn when the
   * controls report movement or something calls `invalidate()`; the slow tick
   * is a safety net for any mutation that forgets to.
   */
  idleFps?: number;
}

/** The near plane as a share of the camera's distance to what it looks at. */
export const NEAR_PER_DISTANCE = 0.001;

/**
 * The near plane to draw with. A scene sets its near plane once, from the
 * dataset's size (`nominal`: 0.1 % of the opening distance), but zooming
 * brings the camera closer than that to the data: a 21 mm store's near plane
 * is 32 µm, so once the view was ~50 µm tall (a 5 µm scale bar) the camera
 * stood inside it and everything was clipped — a black screen. The plane
 * follows the camera in, never further out than the scene set it.
 */
export function nearPlane(nominal: number, distance: number): number {
  const follow = distance * NEAR_PER_DISTANCE;

  return Number.isFinite(follow) && follow > 0
    ? Math.min(nominal, follow)
    : nominal;
}

/**
 * Initializes the Three.js scene, camera, renderer, and controls
 */
export function initializeScene(
  container: HTMLElement,
  options: SceneOptions = {},
): SceneSetup {
  const {
    is2D = false,
    cameraPosition,
    lookAtPosition,
    near,
    far,
    idleFps,
    onFrame,
  } = options;

  // Scene setup
  const scene = new THREE.Scene();

  scene.background = new THREE.Color(0x000000);

  // Camera setup
  const camera = new THREE.PerspectiveCamera(
    75,
    container.clientWidth / container.clientHeight,
    near ?? 0.1,
    far ?? 10000,
  );

  // Set camera position
  if (cameraPosition) {
    camera.position.copy(cameraPosition);
  } else {
    camera.position.set(0, 0, 500);
  }

  // Set camera look-at
  if (lookAtPosition) {
    camera.lookAt(lookAtPosition);
  }

  // Renderer setup. preserveDrawingBuffer keeps the WebGL framebuffer
  // around after compositing so canvas.toBlob() / toDataURL() can read
  // pixels (used by the export-box-overlay screenshot tool).
  const renderer = new THREE.WebGLRenderer({
    antialias: true,
    preserveDrawingBuffer: true,
    powerPreference: "high-performance",
    // For an image drawn over another (ImageLayer's overlay)
    stencil: true,
  });

  renderer.setSize(container.clientWidth, container.clientHeight);
  // Capped: a 3× display would cost nine fragments per CSS pixel for no
  // visible gain on point clouds; the shaders size points in CSS pixels
  renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
  container.appendChild(renderer.domElement);

  // Controls setup based on dimensionality
  let controls: OrbitControls | TrackballControls;

  if (is2D) {
    // 2D: Use OrbitControls with rotation disabled and left-click panning
    const orbitControls = new OrbitControls(camera, renderer.domElement);

    orbitControls.enableRotate = false;
    orbitControls.mouseButtons = {
      LEFT: THREE.MOUSE.PAN,
      MIDDLE: THREE.MOUSE.DOLLY,
      RIGHT: THREE.MOUSE.ROTATE,
    };
    orbitControls.enableDamping = true;
    orbitControls.dampingFactor = 0.25;
    orbitControls.enableZoom = true;
    orbitControls.enablePan = true;
    // Zoom about the cursor (or the middle of a pinch), as a map does
    orbitControls.zoomToCursor = true;
    // Rotation is off, so one finger would do nothing: it pans
    orbitControls.touches = {
      ONE: THREE.TOUCH.PAN,
      TWO: THREE.TOUCH.DOLLY_PAN,
    };

    if (lookAtPosition) {
      orbitControls.target.copy(lookAtPosition);
      orbitControls.update();
    }

    // A zoom about the cursor moves the camera along the cursor's ray but
    // shortens the distance to the target by the full step, so off-centre the
    // target would lift off the data and creep up to the camera: the zoom
    // stalls while that distance (the scale bar) keeps shrinking. Put the
    // target back on the plane it was on when the gesture began.
    const forward = new THREE.Vector3();
    let planeZ = orbitControls.target.z;

    orbitControls.addEventListener("start", () => {
      planeZ = orbitControls.target.z;
    });
    orbitControls.addEventListener("change", () => {
      if (orbitControls.target.z === planeZ) return;
      camera.getWorldDirection(forward);
      if (forward.z === 0) return;
      orbitControls.target
        .copy(camera.position)
        .addScaledVector(forward, (planeZ - camera.position.z) / forward.z);
    });

    controls = orbitControls;
  } else {
    // 3D: Use TrackballControls
    const trackballControls = new TrackballControls(
      camera,
      renderer.domElement,
    );

    trackballControls.rotateSpeed = 1.5;
    trackballControls.zoomSpeed = 1.2;
    trackballControls.panSpeed = 0.8;
    trackballControls.dynamicDampingFactor = 0.15;

    if (lookAtPosition) {
      trackballControls.target.copy(lookAtPosition);
      trackballControls.update();
    }

    controls = trackballControls;
  }

  // Animation loop
  let animationId: number;
  let dirty = true;
  let lastDraw = 0;
  const invalidate = () => {
    dirty = true;
  };

  // Damping and inertia move the camera without any new input, so the controls
  // themselves are what tell us a frame is still worth drawing.
  controls.addEventListener("change", invalidate);

  // Frame instrumentation for the E2E budgets (docs/specs/BUDGETS.md): the
  // interval between drawn frames and the CPU time inside render. A no-op
  // outside NEXT_PUBLIC_E2E=1 — the check is one boolean per frame.
  const instrumented = hooksEnabled();
  if (instrumented) {
    markCamera(() => [
      ...camera.position.toArray(),
      camera.fov,
      camera.aspect,
      ...controls.target.toArray(),
    ]);
  }
  let lastTickAt = 0;
  let lastMemoryAt = 0;
  // Every loop tick reports its interval (main-thread jank); a tick that
  // draws reports its render time too.
  const tick = (now: number, drew: boolean, renderMs: number) => {
    if (!instrumented) return;
    markFrame(lastTickAt ? now - lastTickAt : 0, drew ? renderMs : null);
    lastTickAt = now;
  };
  // The near plane the scene set (at start, or later — a fit to the data
  // sets its own) and the one last drawn with, to tell the two apart
  let nominalNear = camera.near;
  let appliedNear = camera.near;

  const fitNear = () => {
    if (camera.near !== appliedNear) nominalNear = camera.near;
    const near = nearPlane(
      nominalNear,
      camera.position.distanceTo(controls.target),
    );

    if (near !== camera.near) {
      camera.near = near;
      camera.updateProjectionMatrix();
    }
    appliedNear = camera.near;
  };
  const draw = () => {
    fitNear();
    if (!instrumented) {
      renderer.render(scene, camera);

      return;
    }
    const t0 = performance.now();

    renderer.render(scene, camera);
    const t1 = performance.now();

    tick(t0, true, t1 - t0);
    if (t1 - lastMemoryAt > 1000) {
      lastMemoryAt = t1;
      markMemory({
        geometries: renderer.info.memory.geometries,
        textures: renderer.info.memory.textures,
        drawCalls: renderer.info.render.calls,
        points: renderer.info.render.points,
        triangles: renderer.info.render.triangles,
      });
    }
  };

  const animate = () => {
    animationId = requestAnimationFrame(animate);
    controls.update();
    const now = performance.now();

    onFrame?.(now);

    if (idleFps === undefined) {
      draw();

      return;
    }

    if (!dirty && now - lastDraw < 1000 / idleFps) {
      tick(now, false, 0);

      return;
    }

    dirty = false;
    lastDraw = now;
    draw();
  };

  // Handle container resize via ResizeObserver (supports split screen panels)
  const handleResize = () => {
    const width = container.clientWidth;
    const height = container.clientHeight;

    if (width === 0 || height === 0) return;
    camera.aspect = width / height;
    camera.updateProjectionMatrix();
    renderer.setSize(width, height);
    invalidate();
  };

  const resizeObserver = new ResizeObserver(handleResize);

  resizeObserver.observe(container);

  // Cleanup function
  const dispose = () => {
    controls.removeEventListener("change", invalidate);
    resizeObserver.disconnect();
    cancelAnimationFrame(animationId);
    controls.dispose();
    renderer.dispose();
    if (container.contains(renderer.domElement)) {
      container.removeChild(renderer.domElement);
    }
  };

  return {
    scene,
    camera,
    renderer,
    controls,
    animate,
    dispose,
    invalidate,
  };
}
