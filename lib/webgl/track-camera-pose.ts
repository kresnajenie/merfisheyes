import type * as THREE from "three";

export interface CameraPose {
  position: [number, number, number];
  target: [number, number, number];
  up: [number, number, number];
}

interface PoseControls {
  target: THREE.Vector3;
  addEventListener: (type: any, listener: () => void) => void;
  removeEventListener: (type: any, listener: () => void) => void;
}

const SETTLE_MS = 250;

/**
 * Report the camera's pose once the user has moved it and it has come to
 * rest. Nothing is reported for the scene's own framing: a link only carries
 * a camera when someone chose one. Returns the cleanup.
 */
export function trackCameraPose(
  camera: THREE.Camera,
  controls: PoseControls,
  onPose: (pose: CameraPose) => void,
): () => void {
  let touched = false;
  let timer: ReturnType<typeof setTimeout> | null = null;

  const onStart = () => {
    touched = true;
  };
  // Damping keeps the camera moving after the gesture ends, so the pose is
  // read when the changes stop, not when the pointer lifts
  const onChange = () => {
    if (!touched) return;
    if (timer) clearTimeout(timer);
    timer = setTimeout(() => {
      onPose({
        position: camera.position.toArray() as [number, number, number],
        target: controls.target.toArray() as [number, number, number],
        up: camera.up.toArray() as [number, number, number],
      });
    }, SETTLE_MS);
  };

  controls.addEventListener("start", onStart);
  controls.addEventListener("change", onChange);

  return () => {
    if (timer) clearTimeout(timer);
    controls.removeEventListener("start", onStart);
    controls.removeEventListener("change", onChange);
  };
}
