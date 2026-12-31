use crate::error::ChromRenderError;

/// Strict element allowlist for static publication-grade `osi.panel.svg/1` figures.
/// Excludes `<script>`, `<style>`, `<foreignObject>`, `<image>`, `<use>`, `<feImage>`,
/// `<animate*>`, `<set>`, `<iframe>`, `<object>`, `<embed>`, and all namespaced tags.
const ALLOWED_SVG_TAGS: &[&str] = &[
    "svg",
    "g",
    "rect",
    "line",
    "polyline",
    "polygon",
    "path",
    "circle",
    "ellipse",
    "text",
    "tspan",
    "defs",
    "clippath",
    "title",
    "desc",
];

/// Strict XML/element-level allowlist verifier for `osi.panel.svg/1`:
/// - Rejects DTD/ENTITY/CDATA/PI injections and namespaced tags.
/// - Allows ONLY safe static vector elements (blocks `<script>`, `<style>`, `<foreignObject>`,
///   `<image>`, `<use>`, `<feImage>`, `<animate*>`, `<set>`, etc.).
/// - Rejects ANY `on*` event handler attribute regardless of separator (`/`, `\r`, `\t`, quote).
/// - Single-pass entity-decodes attribute values before checking `href`/`xlink:href` against
///   `javascript:`, `vbscript:`, `data:`, `http:`, `https:`, and `//`, and `style` against
///   `url(`, `expression(`, `@import`, `javascript:`.
/// - Ignores benign character data inside `<text>` (e.g. `onset=5.2 min`).
pub fn assert_svg_firewall_clean(svg: &str) -> Result<(), ChromRenderError> {
    let bytes = svg.as_bytes();
    let len = bytes.len();
    let mut pos = 0usize;
    let mut stack: Vec<String> = Vec::new();
    let mut saw_root_svg = false;

    while pos < len {
        let Some(rel_lt) = svg[pos..].find('<') else {
            break;
        };
        pos += rel_lt;

        // Reject DTD, ENTITY, CDATA, and arbitrary declarations
        if svg[pos..].starts_with("<!") {
            if svg[pos..].starts_with("<!--") {
                let end = svg[pos + 4..].find("-->").ok_or_else(|| {
                    ChromRenderError::SvgFirewallViolation("unterminated SVG comment".into())
                })?;
                pos += 4 + end + 3;
                continue;
            }
            return Err(ChromRenderError::SvgFirewallViolation(
                "DTD/ENTITY/CDATA declarations are forbidden in osi.panel.svg/1".into(),
            ));
        }

        // Allow only a clean `<?xml ...?>` declaration before root; reject other PIs (e.g. xml-stylesheet)
        if svg[pos..].starts_with("<?") {
            let end = svg[pos + 2..].find("?>").ok_or_else(|| {
                ChromRenderError::SvgFirewallViolation("unterminated processing instruction".into())
            })?;
            let pi_body = svg[pos + 2..pos + 2 + end].trim_start();
            let lower_pi = pi_body.to_ascii_lowercase();
            if !(lower_pi == "xml"
                || lower_pi.starts_with("xml ")
                || lower_pi.starts_with("xml\t"))
            {
                return Err(ChromRenderError::SvgFirewallViolation(
                    "non-xml processing instruction forbidden in osi.panel.svg/1".into(),
                ));
            }
            pos += 2 + end + 2;
            continue;
        }

        // Closing tag `</tag>`
        if svg[pos..].starts_with("</") {
            let end = svg[pos + 2..].find('>').ok_or_else(|| {
                ChromRenderError::SvgFirewallViolation("unterminated closing tag".into())
            })?;
            let close_tag = svg[pos + 2..pos + 2 + end].trim().to_ascii_lowercase();
            let Some(open_tag) = stack.pop() else {
                return Err(ChromRenderError::SvgFirewallViolation(format!(
                    "unexpected closing tag </{close_tag}>"
                )));
            };
            if open_tag != close_tag {
                return Err(ChromRenderError::SvgFirewallViolation(format!(
                    "mismatched closing tag: expected </{open_tag}>, got </{close_tag}>"
                )));
            }
            pos += 2 + end + 1;
            continue;
        }

        // Opening or self-closing tag `<tag ...>`
        let gt_rel = find_tag_end(&svg[pos + 1..]).ok_or_else(|| {
            ChromRenderError::SvgFirewallViolation("unterminated SVG opening tag".into())
        })?;
        let raw_inner = &svg[pos + 1..pos + 1 + gt_rel];
        let trimmed = raw_inner.trim();
        let self_closing = trimmed.ends_with('/');
        let tag_body = if self_closing {
            trimmed[..trimmed.len() - 1].trim_end()
        } else {
            trimmed
        };

        // Tag name ends at whitespace or `/` (handles `<svg/onload=...>` separator bypass!)
        let tag_end = tag_body
            .find(|c: char| c.is_ascii_whitespace() || c == '/')
            .unwrap_or(tag_body.len());
        let raw_tag = &tag_body[..tag_end];
        if raw_tag.is_empty() {
            return Err(ChromRenderError::SvgFirewallViolation(
                "empty SVG tag name".into(),
            ));
        }
        // Reject namespaced tags (e.g. `svg:script`, `html:script`, `x:animate`)
        if raw_tag.contains(':') {
            return Err(ChromRenderError::SvgFirewallViolation(format!(
                "namespaced SVG tag '<{raw_tag}>' is forbidden in osi.panel.svg/1"
            )));
        }
        let tag_lower = raw_tag.to_ascii_lowercase();
        if !ALLOWED_SVG_TAGS.contains(&tag_lower.as_str()) {
            return Err(ChromRenderError::SvgFirewallViolation(format!(
                "forbidden SVG element '<{raw_tag}>' blocked by allowlist"
            )));
        }

        // Validate root element is `<svg>`
        if stack.is_empty() {
            if saw_root_svg {
                return Err(ChromRenderError::SvgFirewallViolation(
                    "multiple root elements forbidden in osi.panel.svg/1".into(),
                ));
            }
            if tag_lower != "svg" {
                return Err(ChromRenderError::SvgFirewallViolation(format!(
                    "root element must be <svg>, got <{raw_tag}>"
                )));
            }
            saw_root_svg = true;
        }

        // Parse & audit all attributes inside this tag
        validate_tag_attributes(&tag_body[tag_end..])?;

        if !self_closing {
            stack.push(tag_lower);
        }
        pos += 1 + gt_rel + 1;
    }

    if !saw_root_svg || !stack.is_empty() {
        return Err(ChromRenderError::SvgFirewallViolation(
            "missing or unclosed root <svg>...</svg> element".into(),
        ));
    }

    Ok(())
}

fn find_tag_end(s: &str) -> Option<usize> {
    let mut quote: Option<u8> = None;
    for (i, b) in s.bytes().enumerate() {
        match quote {
            Some(q) if b == q => quote = None,
            Some(_) => {}
            None if b == b'"' || b == b'\'' => quote = Some(b),
            None if b == b'>' => return Some(i),
            None => {}
        }
    }
    None
}

fn validate_tag_attributes(attr_str: &str) -> Result<(), ChromRenderError> {
    let bytes = attr_str.as_bytes();
    let len = bytes.len();
    let mut i = 0usize;

    while i < len {
        // Skip whitespace and stray `/` separators (e.g. `<svg/onload=...>`)
        while i < len && (bytes[i].is_ascii_whitespace() || bytes[i] == b'/') {
            i += 1;
        }
        if i >= len {
            break;
        }

        let key_start = i;
        while i < len
            && !bytes[i].is_ascii_whitespace()
            && bytes[i] != b'='
            && bytes[i] != b'/'
        {
            i += 1;
        }
        let raw_key = &attr_str[key_start..i];
        if raw_key.is_empty() {
            continue;
        }
        let key_lower = raw_key.to_ascii_lowercase();
        let local_key = key_lower.rsplit(':').next().unwrap_or(&key_lower);

        // Block ANY `on*` event handler attribute (e.g. `onload`, `onclick`, `onbegin`, `svg:onload`)
        if local_key.starts_with("on") && local_key.len() >= 3 {
            return Err(ChromRenderError::SvgFirewallViolation(format!(
                "forbidden SVG event handler attribute '{raw_key}'"
            )));
        }

        while i < len && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        let val_decoded = if i < len && bytes[i] == b'=' {
            i += 1;
            while i < len && bytes[i].is_ascii_whitespace() {
                i += 1;
            }
            let raw_val = if i < len && (bytes[i] == b'"' || bytes[i] == b'\'') {
                let q = bytes[i];
                i += 1;
                let vs = i;
                while i < len && bytes[i] != q {
                    i += 1;
                }
                let slice = &attr_str[vs..i];
                if i < len {
                    i += 1;
                }
                slice
            } else {
                // Unquoted attribute value (e.g. `<svg/onload=alert(1)>`)
                let vs = i;
                while i < len && !bytes[i].is_ascii_whitespace() && bytes[i] != b'/' {
                    i += 1;
                }
                &attr_str[vs..i]
            };
            decode_xml_entities_once(raw_val)
        } else {
            String::new()
        };

        let val_compact: String = val_decoded
            .chars()
            .filter(|c| !c.is_ascii_control() && !c.is_ascii_whitespace())
            .collect::<String>()
            .to_ascii_lowercase();

        // Audit `href` / `xlink:href` / `src` / `action`
        if matches!(local_key, "href" | "src" | "action")
            && (val_compact.starts_with("javascript:")
                || val_compact.starts_with("vbscript:")
                || val_compact.starts_with("data:")
                || val_compact.starts_with("http:")
                || val_compact.starts_with("https:")
                || val_compact.starts_with("//")
                || val_compact.contains("javascript:")
                || val_compact.contains("data:"))
        {
            return Err(ChromRenderError::SvgFirewallViolation(format!(
                "forbidden URI in '{raw_key}' attribute"
            )));
        }

        // Audit `style` (or any attribute value) for CSS injection vectors
        if local_key == "style"
            && (val_compact.contains("url(")
                || val_compact.contains("expression(")
                || val_compact.contains("@import")
                || val_compact.contains("javascript:"))
        {
            return Err(ChromRenderError::SvgFirewallViolation(
                "forbidden CSS function/URI in 'style' attribute".into(),
            ));
        }

        // Belt-and-suspenders: block `javascript:` or `url(http/data)` in any other attribute too
        if val_compact.contains("javascript:")
            || val_compact.contains("vbscript:")
            || val_compact.contains("url(http")
            || val_compact.contains("url(data:")
            || val_compact.contains("url(//")
        {
            return Err(ChromRenderError::SvgFirewallViolation(format!(
                "forbidden executable or external URI payload in '{raw_key}' attribute"
            )));
        }
    }

    Ok(())
}

/// Single-pass XML entity decoder (named + decimal/hex numeric entities) for firewall inspection.
fn decode_xml_entities_once(s: &str) -> String {
    if !s.contains('&') {
        return s.to_string();
    }
    let mut out = String::with_capacity(s.len());
    let mut rest = s;
    while let Some(amp) = rest.find('&') {
        out.push_str(&rest[..amp]);
        let after = &rest[amp + 1..];
        if let Some(semi) = after.find(';') {
            let entity = &after[..semi];
            let decoded = match entity {
                "amp" => Some('&'),
                "lt" => Some('<'),
                "gt" => Some('>'),
                "quot" => Some('"'),
                "apos" => Some('\''),
                _ if entity.starts_with('#') => {
                    let num_str = &entity[1..];
                    let code = if let Some(hex) = num_str.strip_prefix(['x', 'X']) {
                        u32::from_str_radix(hex, 16).ok()
                    } else {
                        num_str.parse::<u32>().ok()
                    };
                    code.and_then(char::from_u32)
                }
                _ => None,
            };
            if let Some(ch) = decoded {
                out.push(ch);
                rest = &after[semi + 1..];
                continue;
            }
        }
        out.push('&');
        rest = after;
    }
    out.push_str(rest);
    out
}

/// Sanitize and verify an SVG string against the `osi.panel.svg/1` firewall.
pub fn sanitize_svg_firewall(svg: &str) -> Result<String, ChromRenderError> {
    assert_svg_firewall_clean(svg)?;
    Ok(svg.to_string())
}
