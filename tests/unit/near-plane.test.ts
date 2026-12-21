import { describe, expect, it } from "vitest";

import { NEAR_PER_DISTANCE, nearPlane } from "@/lib/webgl/scene-manager";

describe("the near plane follows the camera in", () => {
  // The merged Sonia store: 21,106 µm wide, opened from 1.5× that
  const opening = 21_106 * 1.5;
  const nominal = opening * NEAR_PER_DISTANCE; // 31.7 µm

  it("is the scene's own at the opening view and beyond", () => {
    expect(nearPlane(nominal, opening)).toBe(nominal);
    expect(nearPlane(nominal, opening * 10)).toBe(nominal);
  });

  it("stays in front of the data however close the camera comes", () => {
    // A 5 µm scale bar: the camera ~30 µm off the plane, inside the old near plane
    for (const distance of [30, 5, 0.5, 0.01]) {
      const near = nearPlane(nominal, distance);

      expect(near).toBeGreaterThan(0);
      expect(near).toBeLessThan(distance);
    }
  });

  it("keeps the scene's plane when the distance is unusable", () => {
    expect(nearPlane(nominal, 0)).toBe(nominal);
    expect(nearPlane(nominal, Number.NaN)).toBe(nominal);
  });
});
