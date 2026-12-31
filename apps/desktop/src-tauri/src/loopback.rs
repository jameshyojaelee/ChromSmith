use std::io::{Read, Write};
use std::net::{TcpListener, TcpStream};
use std::thread;
use std::time::Duration;

use chrom_engine::{CHROMSMITH_DESKTOP_PORT, ChromSession, osi_app_v2_manifest};
use chrom_model::POSTURE_NOTICE;
use serde_json::json;

const MAX_REQUEST_BYTES: usize = 8 * 1024;
const IO_TIMEOUT: Duration = Duration::from_secs(2);

/// Start the lightweight local-only OSI companion loopback HTTP server on
/// `127.0.0.1:<CHROMSMITH_DESKTOP_PORT>` (override via `CHROMSMITH_DESKTOP_PORT`).
/// Disabled when `CHROMSMITH_DISABLE_LOOPBACK` is `"1"`, `"true"`, or `"yes"`.
/// Never panics if the port is already bound; simply skips binding and logs to stderr.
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

    let _ = thread::Builder::new()
        .name("chromsmith-loopback".into())
        .spawn(move || {
            for incoming in listener.incoming() {
                match incoming {
                    Ok(stream) => {
                        let sess = session.clone();
                        let _ = thread::Builder::new()
                            .name("chromsmith-loopback-conn".into())
                            .spawn(move || {
                                handle_connection(stream, &sess);
                            });
                    }
                    Err(err) => {
                        eprintln!("chromsmith loopback accept error: {err}");
                    }
                }
            }
        });
}

fn handle_connection(mut stream: TcpStream, session: &ChromSession) {
    let _ = stream.set_read_timeout(Some(IO_TIMEOUT));
    let _ = stream.set_write_timeout(Some(IO_TIMEOUT));

    let mut buf = [0u8; MAX_REQUEST_BYTES];
    let n = match stream.read(&mut buf) {
        Ok(n) if n > 0 => n,
        _ => return,
    };
    let req = match std::str::from_utf8(&buf[..n]) {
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

    let first_line = req.lines().next().unwrap_or("");
    let mut parts = first_line.split_whitespace();
    let method = parts.next().unwrap_or("");
    let raw_target = parts.next().unwrap_or("");
    let path = raw_target.split('?').next().unwrap_or("");

    if method != "GET" {
        write_json_response(
            &mut stream,
            "405 Method Not Allowed",
            &json!({"error": "only GET is supported on local OSI loopback"}).to_string(),
        );
        return;
    }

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
