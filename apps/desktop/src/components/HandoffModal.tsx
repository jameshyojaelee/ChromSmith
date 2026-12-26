import React, { useState } from "react";
import { POSTURE_NOTICE } from "@chromsmith/ui";

interface HandoffModalProps {
  title: string;
  data: Record<string, unknown>;
  svg?: string;
  onClose: () => void;
}

export const HandoffModal: React.FC<HandoffModalProps> = ({
  title,
  data,
  svg,
  onClose,
}) => {
  const [copied, setCopied] = useState(false);
  const serialized = JSON.stringify(data, null, 2);

  const handleCopy = async () => {
    await navigator.clipboard.writeText(svg ?? serialized);
    setCopied(true);
    window.setTimeout(() => setCopied(false), 1800);
  };

  const handleDownload = () => {
    const isSvg = Boolean(svg);
    const blob = new Blob([isSvg ? svg! : serialized], {
      type: isSvg ? "image/svg+xml" : "application/json",
    });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = isSvg ? "chromsmith_figure.svg" : "chromsmith_osi_handoff.json";
    a.click();
    URL.revokeObjectURL(url);
  };

  return (
    <div className="modal-backdrop" onClick={onClose}>
      <div className="modal-card" onClick={(e) => e.stopPropagation()}>
        <div
          className="card-header"
          style={{
            padding: "12px 14px",
            marginBottom: 0,
            borderBottom: "1px solid var(--border-subtle)",
          }}
        >
          <div>
            <div className="card-title">{title}</div>
            <div style={{ fontSize: 11, color: "var(--warn)", fontWeight: 600 }}>
              {POSTURE_NOTICE}
            </div>
          </div>
          <div className="controls-row">
            <button type="button" className="btn btn-sm" onClick={() => void handleCopy()}>
              {copied ? "Copied!" : svg ? "Copy SVG" : "Copy JSON"}
            </button>
            <button type="button" className="btn btn-sm btn-primary" onClick={handleDownload}>
              Download {svg ? "SVG" : "JSON"}
            </button>
            <button type="button" className="btn btn-sm" onClick={onClose}>
              Close
            </button>
          </div>
        </div>

        <div className="modal-body">
          {svg && (
            <div
              style={{
                border: "1px solid var(--border-subtle)",
                borderRadius: 8,
                padding: 8,
                background: "#ffffff",
                overflow: "auto",
              }}
              dangerouslySetInnerHTML={{ __html: svg }}
            />
          )}
          <div>
            <div className="section-label">OSI Handoff v2 Provenance Envelope &amp; Payload</div>
            <pre className="code-box">{serialized}</pre>
          </div>
        </div>
      </div>
    </div>
  );
};
