import React, { useEffect, useRef, useState } from "react";
import { streamAiChat } from "../ipc/client";

interface ChatMsg {
  id: string;
  role: "user" | "assistant";
  text: string;
  streaming?: boolean;
  isError?: boolean;
}

interface AiCopilotDrawerProps {
  activeContextSummary: string;
  strictOffline: boolean;
  onToggleStrictOffline: (val: boolean) => void;
  onCollapse: () => void;
}

export const AiCopilotDrawer: React.FC<AiCopilotDrawerProps> = ({
  activeContextSummary,
  strictOffline,
  onToggleStrictOffline,
  onCollapse,
}) => {
  const [provider, setProvider] = useState<"claude_cli" | "ollama">("claude_cli");
  const [model, setModel] = useState("");
  const [input, setInput] = useState("");
  const [messages, setMessages] = useState<ChatMsg[]>([
    {
      id: "welcome",
      role: "assistant",
      text: "ChromSmith AI Copilot ready. Ask about fraction pooling, delay volume alignment, Exponential Tangent Skim %ee bias, SEC frit-loss recovery, or PDA saturation.",
    },
  ]);
  const [streaming, setStreaming] = useState(false);
  const [statusPhase, setStatusPhase] = useState<string>("Thinking…");
  const [elapsedSec, setElapsedSec] = useState(0);
  const listRef = useRef<HTMLDivElement | null>(null);

  useEffect(() => {
    if (!streaming) return;
    const t0 = performance.now();
    const id = window.setInterval(() => {
      setElapsedSec((performance.now() - t0) / 1000);
    }, 100);
    return () => window.clearInterval(id);
  }, [streaming]);

  useEffect(() => {
    if (listRef.current) {
      listRef.current.scrollTop = listRef.current.scrollHeight;
    }
  }, [messages, statusPhase]);

  const handleSend = async (customPrompt?: string) => {
    const prompt = (customPrompt ?? input).trim();
    if (!prompt || streaming) return;
    if (!customPrompt) setInput("");

    const userMsg: ChatMsg = {
      id: `u-${Date.now()}`,
      role: "user",
      text: prompt,
    };
    const asstId = `a-${Date.now()}`;
    setMessages((prev) => [
      ...prev,
      userMsg,
      { id: asstId, role: "assistant", text: "", streaming: true },
    ]);
    setStreaming(true);
    setStatusPhase("Thinking…");
    setElapsedSec(0);

    const requestId = `req-${Date.now()}`;
    await streamAiChat(
      {
        requestId,
        provider,
        prompt,
        systemContext: activeContextSummary,
        model: model.trim() || undefined,
        strictOffline,
      },
      (ev) => {
        if (ev.kind === "status" && ev.phase) {
          setStatusPhase(ev.phase);
        } else if (ev.kind === "delta" && ev.text) {
          setMessages((prev) =>
            prev.map((m) =>
              m.id === asstId ? { ...m, text: m.text + ev.text } : m
            )
          );
        } else if (ev.kind === "done") {
          setMessages((prev) =>
            prev.map((m) =>
              m.id === asstId
                ? { ...m, text: ev.full_text ?? m.text, streaming: false }
                : m
            )
          );
          setStreaming(false);
        } else if (ev.kind === "error") {
          setMessages((prev) =>
            prev.map((m) =>
              m.id === asstId
                ? {
                    ...m,
                    text: ev.message ?? "Streaming error",
                    streaming: false,
                    isError: true,
                  }
                : m
            )
          );
          setStreaming(false);
        }
      }
    );
  };

  return (
    <div className="ai-drawer">
      <div className="ai-header">
        <div>
          <div style={{ fontWeight: 700, fontSize: 12.5 }}>AI Copilot</div>
          <div style={{ fontSize: 10.5, color: "var(--ink-muted)" }}>
            {strictOffline ? "Air-Gapped (Zero Egress)" : "Live Streaming"}
          </div>
        </div>
        <div className="controls-row" style={{ gap: 6 }}>
          <button
            type="button"
            className={`seg-pill ${strictOffline ? "is-active" : ""}`}
            onClick={() => onToggleStrictOffline(!strictOffline)}
            title="Toggle StrictOffline air-gap lock"
          >
            {strictOffline ? "🔒 StrictOffline ON" : "🔓 StrictOffline OFF"}
          </button>
          <button
            type="button"
            className="btn btn-sm"
            onClick={onCollapse}
            title="Collapse AI panel"
          >
            ×
          </button>
        </div>
      </div>

      <div
        style={{
          padding: "8px 12px",
          borderBottom: "1px solid var(--border-subtle)",
          display: "flex",
          flexDirection: "column",
          gap: 6,
        }}
      >
        <div className="controls-row" style={{ gap: 6 }}>
          <select
            value={provider}
            onChange={(e) => setProvider(e.target.value as "claude_cli" | "ollama")}
            disabled={strictOffline || streaming}
            style={{
              flex: 1,
              fontSize: 11.5,
              padding: "4px 6px",
              borderRadius: 6,
              border: "1px solid var(--border-strong)",
              background: "var(--bg-canvas)",
              color: "var(--ink-primary)",
            }}
          >
            <option value="claude_cli">Claude Code CLI (stream-json)</option>
            <option value="ollama">Ollama Local Loopback (127.0.0.1)</option>
          </select>
          <input
            type="text"
            placeholder={provider === "ollama" ? "llama3.2" : "default model"}
            value={model}
            disabled={strictOffline || streaming}
            onChange={(e) => setModel(e.target.value)}
            style={{
              width: 105,
              fontSize: 11,
              padding: "4px 6px",
              borderRadius: 6,
              border: "1px solid var(--border-strong)",
              background: "var(--bg-canvas)",
              color: "var(--ink-primary)",
              fontFamily: "var(--font-mono)",
            }}
          />
        </div>

        {strictOffline && (
          <div className="alert-banner alert-warn" style={{ padding: "6px 8px", fontSize: 11 }}>
            <strong>StrictOffline Lock Active:</strong> All CLI and local-loopback AI streaming is
            blocked to guarantee zero data egress.
          </div>
        )}
      </div>

      <div ref={listRef} className="ai-messages">
        {messages.map((m) => (
          <div
            key={m.id}
            className={`ai-msg ${m.role}`}
            style={
              m.isError
                ? {
                    borderColor: "var(--danger)",
                    background: "var(--danger-bg)",
                    color: "var(--danger)",
                  }
                : undefined
            }
          >
            {m.text}
            {m.streaming && <span className="ai-stream-cursor" aria-hidden="true" />}
          </div>
        ))}

        {streaming && (
          <div className="ai-stream-status">
            <span className="ai-dots" aria-hidden="true">
              <span />
              <span />
              <span />
            </span>
            <span>
              Working · {elapsedSec.toFixed(1)}s — {statusPhase}
            </span>
          </div>
        )}
      </div>

      <div className="ai-composer">
        <div style={{ display: "flex", flexWrap: "wrap", gap: 4 }}>
          {[
            "Audit active pool purity & delay",
            "Explain tangent skim %ee bias",
            "Check SEC frit loss",
          ].map((q) => (
            <button
              key={q}
              type="button"
              className="seg-pill"
              disabled={streaming}
              onClick={() => void handleSend(q)}
            >
              {q}
            </button>
          ))}
        </div>

        <div style={{ display: "flex", gap: 6 }}>
          <input
            type="text"
            value={input}
            placeholder={
              strictOffline
                ? "Disabled in StrictOffline mode"
                : "Ask ChromSmith Copilot…"
            }
            disabled={streaming}
            onChange={(e) => setInput(e.target.value)}
            onKeyDown={(e) => {
              if (e.key === "Enter" && !e.shiftKey) {
                e.preventDefault();
                void handleSend();
              }
            }}
            style={{
              flex: 1,
              fontSize: 12,
              padding: "6px 8px",
              borderRadius: 7,
              border: "1px solid var(--border-strong)",
              background: "var(--bg-canvas)",
              color: "var(--ink-primary)",
            }}
          />
          <button
            type="button"
            className="btn btn-primary btn-sm"
            disabled={streaming || !input.trim()}
            onClick={() => void handleSend()}
          >
            Send
          </button>
        </div>
      </div>
    </div>
  );
};
