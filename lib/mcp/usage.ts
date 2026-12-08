import type { Caller } from "@/lib/agent/caller";

import { after } from "next/server";

import { prisma } from "@/lib/prisma";

/** How a tool call ended: answered, or answered with an error (a tool that
 * throws — "not found", a bad value — is answered with isError too). */
export type Outcome = "ok" | "error";

export interface ToolCall {
  tool: string;
  durationMs: number;
  outcome: Outcome;
  version: string;
}

/**
 * One row in agent_tool_calls for a tool call made through /mcp: the tool,
 * the caller, its client, how long and how it ended — never the arguments
 * or an error's text (they can hold what the person asked). Written after
 * the response (next/server `after`), and a failure to write is only
 * logged: usage logging never changes what an agent gets.
 */
export function recordToolCall(caller: Caller, call: ToolCall): void {
  const write = () =>
    prisma.agentToolCall
      .create({
        data: {
          ...call,
          tool: call.tool.slice(0, 100),
          userId: caller.kind === "user" ? caller.userId : null,
          grantId: caller.kind === "user" ? caller.grantId : null,
          clientName:
            caller.kind === "user"
              ? (caller.clientName?.slice(0, 200) ?? null)
              : null,
        },
      })
      .then(
        () => undefined,
        (e: unknown) =>
          // eslint-disable-next-line no-console
          console.error("agent_tool_calls: not written:", (e as Error).message),
      );

  try {
    after(write);
  } catch {
    // outside a request (a test, a script): write now, unawaited
    void write();
  }
}
