use std::io::{BufRead, BufReader, Read, Write};
use std::net::TcpStream;
use std::process::{Command, Stdio};
use std::time::Duration;

use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use tauri::{AppHandle, Emitter};

/// Tauri event emitted incrementally during `chrom_ai_chat_stream`.
pub const CHROM_AI_STREAM_EVENT: &str = "chromsmith://ai-stream";

#[derive(Debug, Clone, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum AiProviderKind {
    ClaudeCli,
    Ollama,
}

/// Maximum allowed HTTP chunked-transfer chunk size (16 MiB) to prevent OOM DoS.
const MAX_HTTP_CHUNK_BYTES: usize = 16 * 1024 * 1024;
/// Maximum stderr bytes drained concurrently from Claude CLI subprocess.
const MAX_STDERR_CAPTURE_BYTES: usize = 64 * 1024;

fn default_strict_offline() -> bool {
    true
}

#[derive(Debug, Clone, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct AiChatStreamRequest {
    pub request_id: String,
    pub provider: AiProviderKind,
    pub prompt: String,
    #[serde(default)]
    pub system_context: Option<String>,
    #[serde(default)]
    pub model: Option<String>,
    #[serde(default)]
    pub ollama_port: Option<u16>,
    /// Fail-closed default: `true` unless the caller explicitly disables StrictOffline.
    #[serde(default = "default_strict_offline")]
    pub strict_offline: bool,
}

#[derive(Debug, Clone, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum AiStreamPayload {
    Status {
        request_id: String,
        phase: String,
    },
    Delta {
        request_id: String,
        text: String,
    },
    Done {
        request_id: String,
        full_text: String,
    },
    Error {
        request_id: String,
        message: String,
    },
}

fn zero_egress_env_enabled() -> bool {
    std::env::var("CHROMSMITH_ZERO_EGRESS")
        .map(|v| matches!(v.trim().to_ascii_lowercase().as_str(), "1" | "true" | "yes"))
        .unwrap_or(false)
}

fn validate_model_id(raw: Option<&str>) -> Result<Option<String>, String> {
    let Some(m) = raw.map(str::trim).filter(|s| !s.is_empty()) else {
        return Ok(None);
    };
    if m.starts_with('-') || m.len() > 128 {
        return Err(format!("invalid model identifier: {m:?}"));
    }
    if !m.chars().all(|c| {
        c.is_ascii_alphanumeric() || matches!(c, '-' | '_' | '.' | ':' | '/' | '[' | ']')
    }) {
        return Err(format!("model identifier contains disallowed characters: {m:?}"));
    }
    Ok(Some(m.to_string()))
}

fn emit_event(app: &AppHandle, payload: AiStreamPayload) {
    let _ = app.emit(CHROM_AI_STREAM_EVENT, payload);
}

/// Live-streaming AI Copilot command supporting Claude Code CLI (`stream-json`) and
/// local loopback Ollama (`127.0.0.1`), strictly blocked under `StrictOffline` or
/// `CHROMSMITH_ZERO_EGRESS=1`.
#[tauri::command]
pub async fn chrom_ai_chat_stream(
    app: AppHandle,
    request: AiChatStreamRequest,
) -> Result<String, String> {
    if request.strict_offline || zero_egress_env_enabled() {
        let msg = "StrictOffline / CHROMSMITH_ZERO_EGRESS is active: AI Copilot streaming is disabled to guarantee zero data egress.".to_string();
        emit_event(
            &app,
            AiStreamPayload::Error {
                request_id: request.request_id.clone(),
                message: msg.clone(),
            },
        );
        return Err(msg);
    }

    let model = validate_model_id(request.model.as_deref())?;
    let req_id = request.request_id.clone();
    let app_clone = app.clone();

    tauri::async_runtime::spawn_blocking(move || {
        let res = match request.provider {
            AiProviderKind::ClaudeCli => run_claude_cli_stream(
                &app_clone,
                &req_id,
                &request.prompt,
                request.system_context.as_deref(),
                model.as_deref(),
            ),
            AiProviderKind::Ollama => run_ollama_loopback_stream(
                &app_clone,
                &req_id,
                &request.prompt,
                request.system_context.as_deref(),
                model.as_deref().unwrap_or("llama3.2"),
                request.ollama_port.unwrap_or(11434),
            ),
        };
        match res {
            Ok(full) => {
                emit_event(
                    &app_clone,
                    AiStreamPayload::Done {
                        request_id: req_id,
                        full_text: full.clone(),
                    },
                );
                Ok(full)
            }
            Err(err) => {
                emit_event(
                    &app_clone,
                    AiStreamPayload::Error {
                        request_id: req_id,
                        message: err.clone(),
                    },
                );
                Err(err)
            }
        }
    })
    .await
    .map_err(|e| format!("AI streaming worker panicked: {e}"))?
}

fn run_claude_cli_stream(
    app: &AppHandle,
    request_id: &str,
    prompt: &str,
    system_context: Option<&str>,
    model: Option<&str>,
) -> Result<String, String> {
    emit_event(
        app,
        AiStreamPayload::Status {
            request_id: request_id.to_string(),
            phase: "Connecting to Claude Code CLI…".to_string(),
        },
    );

    let mut args = vec![
        "-p".to_string(),
        "--tools".to_string(),
        String::new(),
        "--output-format".to_string(),
        "stream-json".to_string(),
        "--verbose".to_string(),
        "--include-partial-messages".to_string(),
    ];
    if let Some(m) = model {
        args.push("--model".to_string());
        args.push(m.to_string());
    }

    let mut child = Command::new("claude")
        .args(&args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .map_err(|e| {
            format!("Unable to launch `claude` CLI ({e}). Ensure Claude Code CLI is installed or switch to local Ollama.")
        })?;

    // Drain stderr concurrently on a bounded background thread to prevent 64 KiB pipe deadlocks
    let stderr_handle = child.stderr.take().map(|mut se| {
        std::thread::spawn(move || {
            let mut captured = Vec::new();
            let mut buf = [0u8; 4096];
            loop {
                match se.read(&mut buf) {
                    Ok(0) | Err(_) => break,
                    Ok(n) => {
                        let rem = MAX_STDERR_CAPTURE_BYTES.saturating_sub(captured.len());
                        if rem > 0 {
                            captured.extend_from_slice(&buf[..n.min(rem)]);
                        }
                    }
                }
            }
            String::from_utf8_lossy(&captured).to_string()
        })
    });

    let composed_prompt = match system_context {
        Some(ctx) if !ctx.trim().is_empty() => format!(
            "[ChromSmith Run Context — Research & Process-Development Use Only (Non-GMP Release)]\n{ctx}\n\nUser Question:\n{prompt}"
        ),
        _ => prompt.to_string(),
    };

    if let Some(mut stdin) = child.stdin.take() {
        stdin
            .write_all(composed_prompt.as_bytes())
            .map_err(|e| format!("failed writing prompt to claude stdin: {e}"))?;
    }

    emit_event(
        app,
        AiStreamPayload::Status {
            request_id: request_id.to_string(),
            phase: "Thinking…".to_string(),
        },
    );

    let stdout = child
        .stdout
        .take()
        .ok_or_else(|| "claude stdout unavailable".to_string())?;
    let reader = BufReader::new(stdout);
    let mut accumulated = String::new();
    let mut sent_responding = false;

    for line_res in reader.lines() {
        let line = line_res.map_err(|e| format!("error reading claude stream: {e}"))?;
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if !trimmed.starts_with('{') {
            accumulated.push_str(trimmed);
            accumulated.push('\n');
            emit_event(
                app,
                AiStreamPayload::Delta {
                    request_id: request_id.to_string(),
                    text: format!("{trimmed}\n"),
                },
            );
            continue;
        }

        let Ok(val) = serde_json::from_str::<Value>(trimmed) else {
            continue;
        };
        let frame_type = val.get("type").and_then(|v| v.as_str()).unwrap_or("");
        match frame_type {
            "stream_event" => {
                if let Some(ev) = val.get("event") {
                    match ev.get("type").and_then(|v| v.as_str()) {
                        Some("content_block_delta") => {
                            if let Some(delta) = ev.get("delta") {
                                match delta.get("type").and_then(|v| v.as_str()) {
                                    Some("text_delta") => {
                                        if let Some(txt) =
                                            delta.get("text").and_then(|v| v.as_str())
                                            && !txt.is_empty()
                                        {
                                            if !sent_responding {
                                                sent_responding = true;
                                                emit_event(
                                                    app,
                                                    AiStreamPayload::Status {
                                                        request_id: request_id.to_string(),
                                                        phase: "Responding…".to_string(),
                                                    },
                                                );
                                            }
                                            accumulated.push_str(txt);
                                            emit_event(
                                                app,
                                                AiStreamPayload::Delta {
                                                    request_id: request_id.to_string(),
                                                    text: txt.to_string(),
                                                },
                                            );
                                        }
                                    }
                                    Some("thinking_delta") => {
                                        emit_event(
                                            app,
                                            AiStreamPayload::Status {
                                                request_id: request_id.to_string(),
                                                phase: "Thinking…".to_string(),
                                            },
                                        );
                                    }
                                    _ => {}
                                }
                            }
                        }
                        Some("content_block_start") => {
                            if let Some(name) = ev
                                .get("content_block")
                                .and_then(|cb| cb.get("name"))
                                .and_then(|v| v.as_str())
                            {
                                emit_event(
                                    app,
                                    AiStreamPayload::Status {
                                        request_id: request_id.to_string(),
                                        phase: format!("Running tool: {name}…"),
                                    },
                                );
                            }
                        }
                        _ => {}
                    }
                }
            }
            "result" => {
                if val
                    .get("is_error")
                    .and_then(|v| v.as_bool())
                    .unwrap_or(false)
                {
                    let msg = val
                        .get("result")
                        .and_then(|v| v.as_str())
                        .unwrap_or("Claude CLI reported an error");
                    return Err(msg.to_string());
                }
                if accumulated.is_empty()
                    && let Some(res_txt) = val.get("result").and_then(|v| v.as_str())
                    && !res_txt.is_empty()
                {
                    accumulated.push_str(res_txt);
                    emit_event(
                        app,
                        AiStreamPayload::Delta {
                            request_id: request_id.to_string(),
                            text: res_txt.to_string(),
                        },
                    );
                }
            }
            _ => {}
        }
    }

    let status = child
        .wait()
        .map_err(|e| format!("failed waiting on claude CLI: {e}"))?;
    let stderr_str = stderr_handle
        .and_then(|h| h.join().ok())
        .unwrap_or_default();
    if !status.success() && accumulated.is_empty() {
        return Err(format!(
            "claude CLI exited with status {status}: {}",
            stderr_str.trim()
        ));
    }

    Ok(accumulated)
}

/// Local loopback-only (`127.0.0.1`) HTTP/1.1 streaming client for Ollama `/api/chat`.
fn run_ollama_loopback_stream(
    app: &AppHandle,
    request_id: &str,
    prompt: &str,
    system_context: Option<&str>,
    model: &str,
    port: u16,
) -> Result<String, String> {
    emit_event(
        app,
        AiStreamPayload::Status {
            request_id: request_id.to_string(),
            phase: format!("Connecting to local Ollama (127.0.0.1:{port})…"),
        },
    );

    let mut messages = Vec::new();
    messages.push(json!({
        "role": "system",
        "content": format!(
            "You are ChromSmith AI Copilot for chromatography and protein purification (Research & Process-Development Use Only — Non-GMP Release). Be concise, quantitative, and cite explicit physical caveats. {}",
            system_context.unwrap_or("")
        )
    }));
    messages.push(json!({
        "role": "user",
        "content": prompt
    }));

    let body = serde_json::to_string(&json!({
        "model": model,
        "messages": messages,
        "stream": true
    }))
    .map_err(|e| format!("failed serializing Ollama request: {e}"))?;

    let addr = format!("127.0.0.1:{port}");
    let mut stream = TcpStream::connect(&addr).map_err(|e| {
        format!("Cannot reach local Ollama at {addr} ({e}). Start `ollama serve` locally or switch provider.")
    })?;
    let _ = stream.set_read_timeout(Some(Duration::from_secs(120)));
    let _ = stream.set_write_timeout(Some(Duration::from_secs(15)));

    let http_req = format!(
        "POST /api/chat HTTP/1.1\r\nHost: 127.0.0.1:{port}\r\nContent-Type: application/json\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{}",
        body.len(),
        body
    );
    stream
        .write_all(http_req.as_bytes())
        .map_err(|e| format!("failed writing HTTP request to Ollama: {e}"))?;

    let mut reader = BufReader::new(stream);
    let mut status_line = String::new();
    reader
        .read_line(&mut status_line)
        .map_err(|e| format!("failed reading Ollama HTTP status: {e}"))?;
    if !status_line.contains(" 200 ") {
        return Err(format!("Ollama returned HTTP status: {}", status_line.trim()));
    }

    let mut is_chunked = false;
    loop {
        let mut hdr = String::new();
        let n = reader
            .read_line(&mut hdr)
            .map_err(|e| format!("failed reading Ollama HTTP headers: {e}"))?;
        if n == 0 || hdr == "\r\n" || hdr == "\n" {
            break;
        }
        if hdr.to_ascii_lowercase().contains("transfer-encoding")
            && hdr.to_ascii_lowercase().contains("chunked")
        {
            is_chunked = true;
        }
    }

    emit_event(
        app,
        AiStreamPayload::Status {
            request_id: request_id.to_string(),
            phase: "Responding…".to_string(),
        },
    );

    let mut accumulated = String::new();
    let mut process_json_line = |line: &str| {
        let t = line.trim();
        if t.is_empty() || !t.starts_with('{') {
            return;
        }
        if let Ok(val) = serde_json::from_str::<Value>(t)
            && let Some(delta) = val
                .get("message")
                .and_then(|m| m.get("content"))
                .and_then(|c| c.as_str())
            && !delta.is_empty()
        {
            accumulated.push_str(delta);
            emit_event(
                app,
                AiStreamPayload::Delta {
                    request_id: request_id.to_string(),
                    text: delta.to_string(),
                },
            );
        }
    };

    if is_chunked {
        let mut line_buf = String::new();
        loop {
            let mut size_line = String::new();
            let n = reader
                .read_line(&mut size_line)
                .map_err(|e| format!("Ollama chunk size read error: {e}"))?;
            if n == 0 {
                break;
            }
            let size_hex = size_line.trim().split(';').next().unwrap_or("");
            let chunk_len = usize::from_str_radix(size_hex, 16).map_err(|_| {
                format!("Ollama returned malformed HTTP chunk size header: {size_hex:?}")
            })?;
            if chunk_len == 0 {
                break;
            }
            if chunk_len > MAX_HTTP_CHUNK_BYTES {
                return Err(format!(
                    "Ollama HTTP chunk size {chunk_len} bytes exceeds safety cap {MAX_HTTP_CHUNK_BYTES}"
                ));
            }
            let mut chunk = vec![0u8; chunk_len];
            reader
                .read_exact(&mut chunk)
                .map_err(|e| format!("Ollama chunk body read error: {e}"))?;
            let mut crlf = [0u8; 2];
            let _ = reader.read_exact(&mut crlf);

            let chunk_str = String::from_utf8_lossy(&chunk);
            line_buf.push_str(&chunk_str);
            while let Some(pos) = line_buf.find('\n') {
                let single = line_buf[..pos].to_string();
                line_buf.drain(..=pos);
                process_json_line(&single);
            }
        }
        if !line_buf.trim().is_empty() {
            process_json_line(&line_buf);
        }
    } else {
        for line_res in reader.lines() {
            let line = line_res.map_err(|e| format!("Ollama stream read error: {e}"))?;
            process_json_line(&line);
        }
    }

    Ok(accumulated)
}
