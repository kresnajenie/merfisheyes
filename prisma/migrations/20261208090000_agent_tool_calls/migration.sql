-- CreateTable
CREATE TABLE "agent_tool_calls" (
    "id" TEXT NOT NULL,
    "created_at" TIMESTAMP(3) NOT NULL DEFAULT CURRENT_TIMESTAMP,
    "tool" VARCHAR(100) NOT NULL,
    "user_id" TEXT,
    "grant_id" TEXT,
    "client_name" VARCHAR(200),
    "duration_ms" INTEGER NOT NULL,
    "outcome" VARCHAR(20) NOT NULL,
    "version" VARCHAR(20) NOT NULL,

    CONSTRAINT "agent_tool_calls_pkey" PRIMARY KEY ("id")
);

-- CreateIndex
CREATE INDEX "agent_tool_calls_created_at_idx" ON "agent_tool_calls"("created_at");

-- CreateIndex
CREATE INDEX "agent_tool_calls_tool_created_at_idx" ON "agent_tool_calls"("tool", "created_at");

-- CreateIndex
CREATE INDEX "agent_tool_calls_user_id_created_at_idx" ON "agent_tool_calls"("user_id", "created_at");

