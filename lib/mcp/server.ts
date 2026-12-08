import type { Host } from "@/packages/merfisheyes-mcp/src/host.ts";

import { McpServer, createMcpHandler } from "@modelcontextprotocol/server";

import { VERSION } from "@/packages/merfisheyes-mcp/src/config.ts";
import { instructions } from "@/packages/merfisheyes-mcp/src/instructions.ts";
import { registerAccountTools } from "@/packages/merfisheyes-mcp/src/tools/account.ts";
import { registerCatalogTools } from "@/packages/merfisheyes-mcp/src/tools/catalog.ts";
import { registerLibraryTools } from "@/packages/merfisheyes-mcp/src/tools/library.ts";
import { registerViewTools } from "@/packages/merfisheyes-mcp/src/tools/view.ts";

/** The version `/mcp` reports: the package's, whose tools it serves. */
export const MCP_SERVER_VERSION = VERSION;

/** How each tool call went, for usage logging (lib/mcp/usage.ts). */
export type OnToolCall = (call: {
  tool: string;
  durationMs: number;
  outcome: "ok" | "error";
  version: string;
}) => void;

/**
 * The site's MCP server for one request (MCP.md pillar E): the npm
 * package's own tools (D23) — catalog, library search, account, views — minus those that
 * need the person's computer (signing in there, opening a browser, serving
 * folders). `host` is how they reach the agent API.
 */
export function mcpHandler(host: Host, onToolCall?: OnToolCall) {
  return createMcpHandler(() => {
    const server = new McpServer(
      { name: "merfisheyes", version: MCP_SERVER_VERSION },
      { instructions: instructions(host.site, false) },
    );

    if (onToolCall) timeTools(server, onToolCall);

    registerCatalogTools(server, host);
    registerLibraryTools(server);
    registerAccountTools(server, host);
    registerViewTools(server, host);

    return server;
  });
}

/** Every tool registered on `server` from now on reports its name, time and
 * outcome to `onToolCall` (the arguments are not passed on). */
export function timeTools(server: McpServer, onToolCall: OnToolCall): void {
  const register = server.registerTool.bind(server);

  server.registerTool = ((
    name: string,
    config: unknown,
    cb: (...a: unknown[]) => unknown,
  ) =>
    register(
      name,
      config as never,
      (async (...args: unknown[]) => {
        const t0 = Date.now();
        let outcome: "ok" | "error" = "error";

        try {
          const result = await cb(...args);

          outcome = (result as { isError?: boolean } | null)?.isError
            ? "error"
            : "ok";

          return result;
        } finally {
          try {
            onToolCall({
              tool: name,
              durationMs: Date.now() - t0,
              outcome,
              version: MCP_SERVER_VERSION,
            });
          } catch {
            /* logging never changes a tool's answer */
          }
        }
      }) as never,
    )) as typeof server.registerTool;
}
