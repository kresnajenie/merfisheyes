import { describe, expect, it } from "vitest";

import { assignByPosition } from "@/lib/spatialdata/shapesOverlay";

/**
 * Outlines from another store share no ids with the cells: each goes to the
 * cell whose centre lies in it (lib/spatialdata/shapesOverlay.ts).
 */
describe("outlines given to cells by position", () => {
  // Three 10 µm squares: at the origin, at x = 100, and far away
  const square = (x: number, y: number) => [
    x,
    y,
    x + 10,
    y,
    x + 10,
    y + 10,
    x,
    y + 10,
  ];
  const polygons = {
    coords: Float32Array.from([
      ...square(0, 0),
      ...square(100, 0),
      ...square(5000, 5000),
    ]),
    starts: Uint32Array.from([0, 4, 8, 12]),
  };
  // Cell 0 is in the second square, cell 1 in the first, cell 2 in neither;
  // cell 3 is in the first too, but further from its centre than cell 1
  const cells: [number, number][] = [
    [104, 6],
    [5, 5],
    [50, 50],
    [9, 9],
  ];

  it("each outline takes the cell nearest its centre, or none", () => {
    expect([
      ...assignByPosition(polygons, (c) => cells[c], cells.length),
    ]).toEqual([1, 0, -1]);
  });

  it("works for negative coordinates and outlines across grid buckets", () => {
    const wide = {
      coords: Float32Array.from([-60, -60, 60, -60, 60, 60, -60, 60]),
      starts: Uint32Array.from([0, 4]),
    };

    expect([...assignByPosition(wide, () => [-40, 30], 1)]).toEqual([0]);
  });
});
