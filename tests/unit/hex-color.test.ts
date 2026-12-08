import { describe, expect, it } from "vitest";

import { parseColorMap, parseHex } from "@/lib/utils/hex-color";

describe("hex colours", () => {
  it("reads a hex with or without #, short or long", () => {
    expect(parseHex("#FF8800")).toBe("#ff8800");
    expect(parseHex(" ff8800 ")).toBe("#ff8800");
    expect(parseHex("#f80")).toBe("#ff8800");
    expect(parseHex("#ff880")).toBeNull();
    expect(parseHex("red")).toBeNull();
  });

  it("reads JSON and a Python dict alike", () => {
    const want = { Astro: "#ff0000", "L2/3 IT": "#00ff00" };

    expect(parseColorMap('{"Astro": "#FF0000", "L2/3 IT": "0f0"}')?.colors).toEqual(want);
    expect(
      parseColorMap("{'Astro': '#FF0000',\n 'L2/3 IT': '#00ff00',\n}")?.colors,
    ).toEqual(want);
  });

  it("keeps an apostrophe inside a double-quoted name", () => {
    expect(
      parseColorMap(`{"Purkinje's": '#112233'}`)?.colors,
    ).toEqual({ "Purkinje's": "#112233" });
  });

  it("names the entries that are not hex colours, and refuses non-mappings", () => {
    expect(parseColorMap('{"a": "#123456", "b": "blue", "c": 3}')).toEqual({
      colors: { a: "#123456" },
      invalid: ["b", "c"],
    });
    expect(parseColorMap("[1, 2]")).toBeNull();
    expect(parseColorMap("Astro #ff0000")).toBeNull();
  });
});
