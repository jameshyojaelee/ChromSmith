use std::io::{ErrorKind, Read, Write};
use std::net::{TcpListener, TcpStream};
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::thread;
use std::time::{Duration, Instant};

use chrom_engine::{CHROMSMITH_DESKTOP_PORT, ChromSession, osi_app_v2_manifest};
use chrom_model::POSTURE_NOTICE;
use serde_json::json;

const MAX_REQUEST_BYTES: usize = 8 * 1024;
const MAX_CONCURRENT_CONNS: usize = 16;
const IO_TIMEOUT: Duration = Duration::from_secs(2);

struct ConnGuard(Arc<AtomicUsize>);

impl Drop for ConnGuard {
    fn drop(&mut self) {
        self.0.fetch_sub(1, Ordering::AcqRel);
    }
}

/// Start the lightweight local-only OSI companion loopback HTTP server on
/// `127.0.0.1:<CHROMSMITH_DESKTOP_PORT>` (override via `CHROMSMITH_DESKTOP_PORT`).
/// Disabled when `CHROMSMITH_DISABLE_LOOPBACK` is `"1"`, `"true"`, or `"yes"`.
/// Enforces bounded concurrency (`MAX_CONCURRENT_CONNS`), strict `Host` header validation
/// against DNS rebinding, and bounded read/write deadlines.
pub fn spawn_loopback_server(session: ChromSession) {
    let disabled = std::env::var("CHROMSMITH_DISABLE_LOOPBACK")
        .map(|v| matches!(v.trim().to_ascii_lowercase().as_str(), "1" | "true" | "yes"))
        .unwrap_or(false);
    if disabled {
        return;
    }

    let port = std::env::var("CHROMSMITH_DESKTOP_PORT")
        .ok()
        .and_then(|v| v.trim().parse::<u16>().ok())
        .filter(|&p| p >= 1024)
        .unwrap_or(CHROMSMITH_DESKTOP_PORT);

    let addr = format!("127.0.0.1:{port}");
    let listener = match TcpListener::bind(&addr) {
        Ok(l) => l,
        Err(err) => {
            eprintln!("chromsmith loopback server skipped on {addr}: {err}");
            return;
        }
    };

    let active_conns = Arc::new(AtomicUsize::new(0));
    let _ = thread::Builder::new()
        .name("chromsmith-loopback".into())
        .spawn(move || {
            for incoming in listener.incoming() {
                match incoming {
                    Ok(mut stream) => {
                        let prev = active_conns.fetch_add(1, Ordering::AcqRel);
                        if prev >= MAX_CONCURRENT_CONNS {
                            active_conns.fetch_sub(1, Ordering::AcqRel);
                            let _ = stream.set_write_timeout(Some(Duration::from_millis(250)));
                            write_json_response(
                                &mut stream,
                                "503 Service Unavailable",
                                &json!({"error": "too many concurrent loopback connections"})
                                    .to_string(),
                            );
                            continue;
                        }
                        let guard = ConnGuard(Arc::clone(&active_conns));
                        let sess = session.clone();
                        let spawned = thread::Builder::new()
                            .name("chromsmith-loopback-conn".into())
                            .spawn(move || {
                                let _guard = guard;
                                handle_connection(stream, &sess, port);
                            });
                        if let Err(err) = spawned {
                            eprintln!("chromsmith loopback worker spawn error: {err}");
                        }
                    }
                    Err(err) => {
                        eprintln!("chromsmith loopback accept error: {err}");
                    }
                }
            }
        });
}

enum ReadRequestOutcome {
    Complete(Vec<u8>),
    TooLarge,
    TimedOut,
    EmptyOrClosed,
}

fn read_http_head(stream: &mut TcpStream) -> ReadRequestOutcome {
    let deadline = Instant::now() + IO_TIMEOUT;
    let mut buf = Vec::with_capacity(1024);
    let mut chunk = [0u8; 1024];

    loop {
        let now = Instant::now();
        if now >= deadline {
            return ReadRequestOutcome::TimedOut;
        }
        let remaining = deadline.saturating_duration_since(now);
        let _ = stream.set_read_timeout(Some(remaining));

        match stream.read(&mut chunk) {
            Ok(0) => {
                return if buf.is_empty() {
                    ReadRequestOutcome::EmptyOrClosed
                } else {
                    ReadRequestOutcome::Complete(buf)
                };
            }
            Ok(n) => {
                if buf.len().saturating_add(n) > MAX_REQUEST_BYTES {
                    return ReadRequestOutcome::TooLarge;
                }
                buf.extend_from_slice(&chunk[..n]);
                if buf.windows(4).any(|w| w == b"\r\n\r\n")
                    || buf.windows(2).any(|w| w == b"\n\n")
                {
                    return ReadRequestOutcome::Complete(buf);
                }
            }
            Err(err) => {
                if err.kind() == ErrorKind::Interrupted {
                    continue;
                }
                if matches!(err.kind(), ErrorKind::WouldBlock | ErrorKind::TimedOut) {
                    return ReadRequestOutcome::TimedOut;
                }
                return ReadRequestOutcome::EmptyOrClosed;
            }
        }
    }
}

fn is_allowed_loopback_host(host_value: &str, bound_port: u16) -> bool {
    let trimmed = host_value.trim().to_ascii_lowercase();
    let expected_ip = format!("127.0.0.1:{bound_port}");
    let expected_local = format!("localhost:{bound_port}");
    let expected_v6 = format!("[::1]:{bound_port}");
    trimmed == expected_ip || trimmed == expected_local || trimmed == expected_v6
}

fn handle_connection(mut stream: TcpStream, session: &ChromSession, bound_port: u16) {
    let _ = stream.set_write_timeout(Some(IO_TIMEOUT));

    let raw = match read_http_head(&mut stream) {
        ReadRequestOutcome::Complete(bytes) => bytes,
        ReadRequestOutcome::TooLarge => {
            write_json_response(
                &mut stream,
                "431 Request Header Fields Too Large",
                &json!({"error": "request header exceeds 8 KiB limit"}).to_string(),
            );
            return;
        }
        ReadRequestOutcome::TimedOut => {
            write_json_response(
                &mut stream,
                "408 Request Timeout",
                &json!({"error": "request timed out"}).to_string(),
            );
            return;
        }
        ReadRequestOutcome::EmptyOrClosed => return,
    };

    let req = match std::str::from_utf8(&raw) {
        Ok(s) => s,
        Err(_) => {
            write_json_response(
                &mut stream,
                "400 Bad Request",
                &json!({"error": "invalid UTF-8 request"}).to_string(),
            );
            return;
        }
    };

    let mut lines = req.lines();
    let Some(first_line) = lines.next() else {
        write_json_response(
            &mut stream,
            "400 Bad Request",
            &json!({"error": "empty HTTP request"}).to_string(),
        );
        return;
    };
    let mut parts = first_line.split_whitespace();
    let method = parts.next().unwrap_or("");
    let raw_target = parts.next().unwrap_or("");
    let version = parts.next().unwrap_or("");
    if method.is_empty() || raw_target.is_empty() || !version.starts_with("HTTP/1.") {
        write_json_response(
            &mut stream,
            "400 Bad Request",
            &json!({"error": "malformed HTTP request line"}).to_string(),
        );
        return;
    }

    // DNS-rebinding protection: require explicit loopback Host header matching bound port
    let mut host_header: Option<&str> = None;
    let mut host_count = 0usize;
    for line in lines {
        if line.is_empty() {
            break;
        }
        if let Some((k, v)) = line.split_once(':')
            && k.trim().eq_ignore_ascii_case("host")
        {
            host_header = Some(v.trim());
            host_count += 1;
        }
    }
    let Some(host) = host_header else {
        write_json_response(
            &mut stream,
            "403 Forbidden",
            &json!({"error": "missing loopback Host header"}).to_string(),
        );
        return;
    };
    if host_count != 1 || !is_allowed_loopback_host(host, bound_port) {
        write_json_response(
            &mut stream,
            "403 Forbidden",
            &json!({"error": "disallowed Host header (DNS rebinding guard)"}).to_string(),
        );
        return;
    }

    if method != "GET" {
        write_json_response(
            &mut stream,
            "405 Method Not Allowed",
            &json!({"error": "only GET is supported on local OSI loopback"}).to_string(),
        );
        return;
    }

    let path = raw_target.split('?').next().unwrap_or("");
    match path {
        "/health" => {
            let body = json!({
                "status": "ok",
                "app": "chromsmith",
                "version": env!("CARGO_PKG_VERSION"),
            })
            .to_string();
            write_json_response(&mut stream, "200 OK", &body);
        }
        "/manifest" => {
            let body = osi_app_v2_manifest().to_string();
            write_json_response(&mut stream, "200 OK", &body);
        }
        "/status" => {
            let run_count = session.run_ids().map(|v| v.len()).unwrap_or(0);
            let active = session.active_run().ok();
            let body = json!({
                "app": "chromsmith",
                "version": env!("CARGO_PKG_VERSION"),
                "posture": POSTURE_NOTICE,
                "run_count": run_count,
                "active_run": active.map(|r| json!({
                    "id": r.id,
                    "title": r.title,
                    "modality": r.modality,
                })),
            })
            .to_string();
            write_json_response(&mut stream, "200 OK", &body);
        }
        _ => {
            write_json_response(
                &mut stream,
                "404 Not Found",
                &json!({"error": "unknown endpoint"}).to_string(),
            );
        }
    }
}

fn write_json_response(stream: &mut TcpStream, status: &str, body: &str) {
    let resp = format!(
        "HTTP/1.1 {status}\r\n\
         Content-Type: application/json; charset=utf-8\r\n\
         X-Content-Type-Options: nosniff\r\n\
         Cache-Control: no-store\r\n\
         Content-Length: {}\r\n\
         Connection: close\r\n\r\n{body}",
        body.len()
    );
    let _ = stream.write_all(resp.as_bytes());
    let _ = stream.flush();
}

#[cfg(test)]
mod tests {
    use super::*;

    fn roundtrip_request(chunks: &[&[u8]], session: &ChromSession) -> String {
        let listener = TcpListener::bind("127.0.0.1:0").unwrap();
        let port = listener.local_addr().unwrap().port();
        let sess = session.clone();
        let server = thread::spawn(move || {
            let (stream, _) = listener.accept().unwrap();
            handle_connection(stream, &sess, port);
        });
        let mut client = TcpStream::connect(("127.0.0.1", port)).unwrap();
        for c in chunks {
            let replaced = String::from_utf8_lossy(c).replace("{PORT}", &port.to_string());
            client.write_all(replaced.as_bytes()).unwrap();
            client.flush().unwrap();
            thread::sleep(Duration::from_millis(5));
        }
        let mut resp = String::new();
        client.read_to_string(&mut resp).unwrap();
        server.join().unwrap();
        resp
    }

    #[test]
    fn loopback_rejects_dns_rebinding_oversize_and_handles_fragmented_get() {
        let session = ChromSession::new();

        // Fragmented valid GET /health across two TCP chunks
        let ok = roundtrip_request(
            &[b"GET /health HTTP/1.1\r\n", b"Host: 127.0.0.1:{PORT}\r\n\r\n"],
            &session,
        );
        assert!(ok.starts_with("HTTP/1.1 200 OK"), "got: {ok}");
        assert!(ok.contains("\"status\":\"ok\""));

        // DNS rebinding Host header rejected with 403
        let rebind = roundtrip_request(
            &[b"GET /status HTTP/1.1\r\nHost: evil.attacker.test:{PORT}\r\n\r\n"],
            &session,
        );
        assert!(rebind.starts_with("HTTP/1.1 403 Forbidden"), "got: {rebind}");

        // Missing Host header rejected with 403
        let missing = roundtrip_request(&[b"GET /status HTTP/1.1\r\n\r\n"], &session);
        assert!(missing.starts_with("HTTP/1.1 403 Forbidden"), "got: {missing}");

        // Non-GET rejected with 405
        let post = roundtrip_request(
            &[b"POST /status HTTP/1.1\r\nHost: localhost:{PORT}\r\n\r\n"],
            &session,
        );
        assert!(post.starts_with("HTTP/1.1 405 Method Not Allowed"), "got: {post}");

        // Duplicate Host header rejected with 403
        let dup_host = roundtrip_request(
            &[b"GET /status HTTP/1.1\r\nHost: 127.0.0.1:{PORT}\r\nHost: evil.test:{PORT}\r\n\r\n"],
            &session,
        );
        assert!(dup_host.starts_with("HTTP/1.1 403 Forbidden"), "got: {dup_host}");

        // Oversize > 8 KiB rejected with 431
        let big = format!(
            "GET /health HTTP/1.1\r\nHost: 127.0.0.1:{{PORT}}\r\nX-Pad: {}\r\n\r\n",
            "A".repeat(9000)
        );
        let oversize = roundtrip_request(&[big.as_bytes()], &session);
        assert!(
            oversize.starts_with("HTTP/1.1 431 Request Header Fields Too Large"),
            "got: {oversize}"
        );
    }
}
