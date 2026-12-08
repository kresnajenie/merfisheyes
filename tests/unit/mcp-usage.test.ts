import { describe, expect, it, vi } from "vitest";

/** lib/mcp/usage.ts: one agent_tool_calls row per /mcp tool call, written
 * after the response; a failed write is only logged. */

const create = vi.fn();

vi.mock("@/lib/prisma", () => ({ prisma: { agentToolCall: { create } } }));
vi.mock("next/server", () => ({
  after: (fn: () => unknown) => {
    void fn();
  },
}));

const { recordToolCall } = await import("@/lib/mcp/usage");

const user = {
  kind: "user" as const,
  userId: "u1",
  role: "USER",
  isAdmin: false,
  via: "oauth" as const,
  scopes: new Set(["catalog:read"]),
  projects: "all" as const,
  grantId: "g1",
  clientName: "Claude",
};

describe("usage logging", () => {
  it("writes the tool, the caller and its client, the time and the outcome", async () => {
    create.mockReset();
    create.mockResolvedValue({});
    recordToolCall(user, { tool: "meyes_find_datasets", durationMs: 120, outcome: "ok", version: "0.5.2" });
    await vi.waitFor(() => expect(create).toHaveBeenCalledTimes(1));
    expect(create.mock.calls[0][0].data).toEqual({
      tool: "meyes_find_datasets",
      durationMs: 120,
      outcome: "ok",
      version: "0.5.2",
      userId: "u1",
      grantId: "g1",
      clientName: "Claude",
    });
  });

  it("never throws when the database does", async () => {
    create.mockReset();
    const err = vi.spyOn(console, "error").mockImplementation(() => {});

    create.mockImplementation(() => Promise.reject(new Error("connection refused")));
    expect(() =>
      recordToolCall({ kind: "anonymous" }, { tool: "x", durationMs: 1, outcome: "error", version: "0" }),
    ).not.toThrow();
    await vi.waitFor(() => expect(err).toHaveBeenCalled());
    expect(create.mock.calls[0][0].data.userId).toBeNull();
    err.mockRestore();
  });
});
