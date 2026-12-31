use crate::error::ChromRenderError;

/// Strict element allowlist for static publication-grade `osi.panel.svg/1` figures.
/// Excludes `<script>`, `<style>`, `<foreignObject>`, `<image>`, `<use>`, `<feImage>`,
/// `<animate*>`, `<set>`, `<iframe>`, `<object>`, `<embed>`, `<a>`, and all namespaced tags.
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

/// Strict attribute-name allowlist (lowercased) for static `osi.panel.svg/1` vector figures.
/// Explicitly excludes ALL `on*` event handlers, `style`, `href`, `xlink:href`, `src`,
/// `action`, `formaction`, and external resource references.
const ALLOWED_SVG_ATTRS: &[&str] = &[
    "xmlns",
    "id",
    "class",
    "viewbox",
    "width",
    "height",
    "preserveaspectratio",
    "x",
    "y",
    "x1",
    "y1",
    "x2",
    "y2",
    "cx",
    "cy",
    "r",
    "rx",
    "ry",
    "d",
    "points",
    "dx",
    "dy",
    "transform",
    "fill",
    "fill-opacity",
    "fill-rule",
    "stroke",
    "stroke-width",
    "stroke-opacity",
    "stroke-dasharray",
    "stroke-dashoffset",
    "stroke-linecap",
    "stroke-linejoin",
    "stroke-miterlimit",
    "opacity",
    "visibility",
    "display",
    "color",
    "vector-effect",
    "shape-rendering",
    "font-family",
    "font-size",
    "font-weight",
    "font-style",
    "text-anchor",
    "dominant-baseline",
    "alignment-baseline",
    "letter-spacing",
    "word-spacing",
    "text-decoration",
    "clip-path",
    "clip-rule",
    "mask",
    "filter",
    "role",
    "aria-label",
    "aria-hidden",
    "xml:space",
];

/// Strict XML/element/attribute allowlist verifier for `osi.panel.svg/1`:
/// - Rejects ALL `<!...>` declarations including DTD/ENTITY/CDATA and ALL XML comments `<!--...-->`
///   (eliminates abrupt HTML5 comment breakouts `<!--><script>` / `<!---><script>`).
/// - Allows `<?xml ...?>` ONLY at byte 0 with no `<` or `>` inside; rejects all other PIs.
/// - Enforces strict XML tag and quoted-attribute grammar: rejects stray `=`, unquoted values,
///   quotes inside attribute names, stray `/` inside tag bodies, and `<` inside tag bodies
///   (eliminates infinite-loop DoS on `<svg =a>` and quote-desync XSS).
/// - Allows ONLY static vector elements in `ALLOWED_SVG_TAGS` and safe presentation/geometry/text
///   attributes in `ALLOWED_SVG_ATTRS` (rejects `style`, `on*`, `href`, `xlink:href`, etc.).
/// - Restricts any `url(...)` value to exact local fragment `url(#local-id)` matching
///   `^[A-Za-z_][A-Za-z0-9_.-]*$` (blocks external URL exfiltration).
/// - Rejects unknown XML/HTML5 named entities (`&colon;`, `&NewLine;`, etc.) in attribute values;
///   allows only `&amp;`, `&lt;`, `&gt;`, `&quot;`, `&apos;`, and bounded numeric entities.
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

        // Reject ALL `<!...>` declarations including DTD, ENTITY, CDATA, and XML comments
        if svg[pos..].starts_with("<!") {
            return Err(ChromRenderError::SvgFirewallViolation(
                "DTD/ENTITY/CDATA declarations and XML comments are forbidden in osi.panel.svg/1"
                    .into(),
            ));
        }

        // Allow `<?xml ...?>` ONLY at byte 0 with no `<` or `>` inside; reject all other PIs
        if svg[pos..].starts_with("<?") {
            if pos != 0 {
                return Err(ChromRenderError::SvgFirewallViolation(
                    "processing instructions are forbidden after byte 0 in osi.panel.svg/1".into(),
                ));
            }
            let end = svg[pos + 2..].find("?>").ok_or_else(|| {
                ChromRenderError::SvgFirewallViolation("unterminated processing instruction".into())
            })?;
            let pi_body = &svg[pos + 2..pos + 2 + end];
            if pi_body.contains('<') || pi_body.contains('>') {
                return Err(ChromRenderError::SvgFirewallViolation(
                    "illegal angle bracket inside XML declaration".into(),
                ));
            }
            let lower_pi = pi_body.trim_start().to_ascii_lowercase();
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
            let raw_close = &svg[pos + 2..pos + 2 + end];
            if raw_close.contains('<') || raw_close.contains('/') {
                return Err(ChromRenderError::SvgFirewallViolation(
                    "malformed closing tag in osi.panel.svg/1".into(),
                ));
            }
            let close_trimmed = raw_close.trim();
            if close_trimmed.is_empty()
                || !close_trimmed
                    .bytes()
                    .all(|b| b.is_ascii_alphanumeric() || b == b'-' || b == b'_')
            {
                return Err(ChromRenderError::SvgFirewallViolation(format!(
                    "invalid closing tag name '</{close_trimmed}>'"
                )));
            }
            let close_tag = close_trimmed.to_ascii_lowercase();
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

        // Opening or self-closing tag `<tag ...>` (strictly forbids `<` anywhere inside tag body)
        let gt_rel = find_tag_end_strict(&svg[pos + 1..])?;
        let raw_inner = &svg[pos + 1..pos + 1 + gt_rel];
        let trimmed = raw_inner.trim_end();
        if trimmed.is_empty() || raw_inner.as_bytes()[0].is_ascii_whitespace() {
            return Err(ChromRenderError::SvgFirewallViolation(
                "empty or whitespace-prefixed SVG tag name".into(),
            ));
        }

        let self_closing = raw_inner.ends_with('/');
        let tag_body = if self_closing {
            raw_inner[..raw_inner.len() - 1].trim_end()
        } else {
            trimmed
        };

        // Strict XML tag name: must end at ASCII whitespace or end of tag_body
        let tag_end = tag_body
            .find(|c: char| c.is_ascii_whitespace())
            .unwrap_or(tag_body.len());
        let raw_tag = &tag_body[..tag_end];
        if raw_tag.is_empty() {
            return Err(ChromRenderError::SvgFirewallViolation(
                "empty SVG tag name".into(),
            ));
        }
        // Reject namespaced tags (e.g. `svg:script`) and separator bypasses (e.g. `<svg/onload=...>`)
        if !raw_tag.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'-' || b == b'_') {
            return Err(ChromRenderError::SvgFirewallViolation(format!(
                "invalid or namespaced SVG tag '<{raw_tag}>' is forbidden in osi.panel.svg/1"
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

        // Strictly parse & audit all attributes inside this tag
        validate_tag_attributes(&tag_lower, &tag_body[tag_end..])?;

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

/// Locate the closing `>` of an opening tag while strictly forbidding `<` anywhere inside
/// the tag body (including inside attribute quotes, per XML 1.0 AttValue grammar).
fn find_tag_end_strict(s: &str) -> Result<usize, ChromRenderError> {
    let mut quote: Option<u8> = None;
    for (i, b) in s.bytes().enumerate() {
        if b == b'<' {
            return Err(ChromRenderError::SvgFirewallViolation(
                "illegal '<' inside SVG tag body".into(),
            ));
        }
        match quote {
            Some(q) if b == q => quote = None,
            Some(_) => {}
            None if b == b'"' || b == b'\'' => quote = Some(b),
            None if b == b'>' => return Ok(i),
            None => {}
        }
    }
    Err(ChromRenderError::SvgFirewallViolation(
        "unterminated SVG opening tag".into(),
    ))
}

fn is_valid_attr_name_start(b: u8) -> bool {
    b.is_ascii_alphabetic() || b == b'_'
}

fn is_valid_attr_name_char(b: u8) -> bool {
    b.is_ascii_alphanumeric() || matches!(b, b'-' | b'_' | b':')
}

fn is_valid_local_id(id: &str) -> bool {
    let bytes = id.as_bytes();
    if bytes.is_empty() {
        return false;
    }
    let first = bytes[0];
    if !(first.is_ascii_alphabetic() || first == b'_') {
        return false;
    }
    bytes[1..]
        .iter()
        .all(|&b| b.is_ascii_alphanumeric() || matches!(b, b'_' | b'.' | b'-'))
}

/// Validate that a `url(...)` attribute value references ONLY a safe local fragment
/// `url(#local-id)` where `local-id` matches `^[A-Za-z_][A-Za-z0-9_.-]*$`.
fn validate_local_url_value(raw_key: &str, decoded: &str) -> Result<(), ChromRenderError> {
    let trimmed = decoded.trim();
    if trimmed.len() < 6 {
        return Err(ChromRenderError::SvgFirewallViolation(format!(
            "malformed url(...) in '{raw_key}' attribute"
        )));
    }
    let Some(prefix) = trimmed.as_bytes().get(..4) else {
        return Err(ChromRenderError::SvgFirewallViolation(format!(
            "malformed url(...) in '{raw_key}' attribute"
        )));
    };
    if !prefix.eq_ignore_ascii_case(b"url(") || !trimmed.ends_with(')') {
        return Err(ChromRenderError::SvgFirewallViolation(format!(
            "non-canonical url(...) value in '{raw_key}' attribute"
        )));
    }
    let Some(raw_inner) = trimmed.get(4..trimmed.len() - 1) else {
        return Err(ChromRenderError::SvgFirewallViolation(format!(
            "malformed url(...) body in '{raw_key}' attribute"
        )));
    };
    let mut inner = raw_inner.trim();
    if (inner.starts_with('"') && inner.ends_with('"') && inner.len() >= 2)
        || (inner.starts_with('\'') && inner.ends_with('\'') && inner.len() >= 2)
    {
        inner = inner[1..inner.len() - 1].trim();
    }
    let Some(local_id) = inner.strip_prefix('#') else {
        return Err(ChromRenderError::SvgFirewallViolation(format!(
            "external or non-fragment url(...) forbidden in '{raw_key}' attribute"
        )));
    };
    if !is_valid_local_id(local_id) {
        return Err(ChromRenderError::SvgFirewallViolation(format!(
            "invalid local fragment id in '{raw_key}' url(#...) attribute"
        )));
    }
    Ok(())
}

/// Strictly validate CSS-parsed paint attributes (`fill`, `stroke`) against a static allowlist:
/// `none`, `currentColor`, ASCII named colors, `#hex` (3/4/6/8 hex digits), numeric
/// `rgb()`/`rgba()`/`hsl()`/`hsla()`, or validated local `url(#local-id)`.
/// Rejects CSS backslash escapes (`\`), CSS comments (`/*`), and any external/arbitrary functions.
fn validate_static_paint_value(raw_key: &str, decoded: &str) -> Result<(), ChromRenderError> {
    let trimmed = decoded.trim();
    if trimmed.is_empty() || trimmed.contains('\\') || trimmed.contains("/*") {
        return Err(ChromRenderError::SvgFirewallViolation(format!(
            "forbidden CSS escape, comment, or empty value in '{raw_key}' attribute"
        )));
    }
    if trimmed.eq_ignore_ascii_case("none")
        || trimmed.eq_ignore_ascii_case("currentcolor")
        || trimmed.eq_ignore_ascii_case("transparent")
    {
        return Ok(());
    }
    if let Some(hex) = trimmed.strip_prefix('#') {
        if matches!(hex.len(), 3 | 4 | 6 | 8) && hex.bytes().all(|b| b.is_ascii_hexdigit()) {
            return Ok(());
        }
        return Err(ChromRenderError::SvgFirewallViolation(format!(
            "invalid hex paint color '{trimmed}' in '{raw_key}' attribute"
        )));
    }
    if (3..=24).contains(&trimmed.len()) && trimmed.bytes().all(|b| b.is_ascii_alphabetic()) {
        return Ok(());
    }
    if trimmed
        .as_bytes()
        .get(..4)
        .is_some_and(|p| p.eq_ignore_ascii_case(b"url("))
    {
        return validate_local_url_value(raw_key, trimmed);
    }
    if let Some(open) = trimmed.find('(')
        && trimmed.ends_with(')')
    {
        let func = trimmed[..open].trim();
        let args = &trimmed[open + 1..trimmed.len() - 1];
        if (func.eq_ignore_ascii_case("rgb")
            || func.eq_ignore_ascii_case("rgba")
            || func.eq_ignore_ascii_case("hsl")
            || func.eq_ignore_ascii_case("hsla"))
            && !args.is_empty()
            && args.bytes().all(|b| {
                b.is_ascii_digit()
                    || matches!(b, b'.' | b',' | b'%' | b'/' | b'+' | b'-' | b' ' | b'\t')
            })
        {
            return Ok(());
        }
    }
    Err(ChromRenderError::SvgFirewallViolation(format!(
        "paint attribute '{raw_key}' value '{trimmed}' rejected by static paint allowlist"
    )))
}

fn validate_tag_attributes(tag_lower: &str, attr_str: &str) -> Result<(), ChromRenderError> {
    let bytes = attr_str.as_bytes();
    let len = bytes.len();
    let mut i = 0usize;

    while i < len {
        while i < len && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        if i >= len {
            break;
        }

        // Strict XML attribute name: reject stray `=`, `/`, quotes, or non-name start chars
        if !is_valid_attr_name_start(bytes[i]) {
            return Err(ChromRenderError::SvgFirewallViolation(format!(
                "invalid attribute syntax starting with '{}' in <{tag_lower}>",
                bytes[i] as char
            )));
        }
        let key_start = i;
        while i < len && is_valid_attr_name_char(bytes[i]) {
            i += 1;
        }
        let raw_key = &attr_str[key_start..i];
        let key_lower = raw_key.to_ascii_lowercase();

        // Must have `=` (with optional whitespace) followed by a quoted attribute value
        while i < len && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        if i >= len || bytes[i] != b'=' {
            return Err(ChromRenderError::SvgFirewallViolation(format!(
                "attribute '{raw_key}' in <{tag_lower}> missing '=' value assignment"
            )));
        }
        i += 1; // consume '='
        while i < len && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        if i >= len || (bytes[i] != b'"' && bytes[i] != b'\'') {
            return Err(ChromRenderError::SvgFirewallViolation(format!(
                "unquoted attribute value for '{raw_key}' in <{tag_lower}> is forbidden"
            )));
        }
        let q = bytes[i];
        i += 1; // consume opening quote
        let val_start = i;
        while i < len && bytes[i] != q {
            i += 1;
        }
        if i >= len {
            return Err(ChromRenderError::SvgFirewallViolation(format!(
                "unterminated quoted attribute value for '{raw_key}' in <{tag_lower}>"
            )));
        }
        let raw_val = &attr_str[val_start..i];
        i += 1; // consume closing quote

        // Require whitespace separation between consecutive attributes (strict XML 1.0)
        if i < len && !bytes[i].is_ascii_whitespace() {
            return Err(ChromRenderError::SvgFirewallViolation(format!(
                "missing whitespace after attribute '{raw_key}' in <{tag_lower}>"
            )));
        }

        // Strict attribute-name allowlist (blocks all on*, style, href, xlink:href, src, action, etc.)
        if !ALLOWED_SVG_ATTRS.contains(&key_lower.as_str()) {
            return Err(ChromRenderError::SvgFirewallViolation(format!(
                "forbidden SVG attribute '{raw_key}' blocked by strict allowlist"
            )));
        }

        // Strict single-pass entity decoding (rejects unknown HTML5/XML named entities like &colon;)
        let val_decoded = decode_xml_entities_strict(raw_val)?;
        if val_decoded.contains('<') || val_decoded.contains('>') {
            // Re-encoded `<` / `>` inside allowlisted attribute values is never needed by static SVG
            return Err(ChromRenderError::SvgFirewallViolation(format!(
                "decoded angle bracket forbidden in '{raw_key}' attribute"
            )));
        }

        // `xmlns` is permitted ONLY on root `<svg>` and ONLY for the standard SVG namespace
        if key_lower == "xmlns" {
            if tag_lower != "svg" || val_decoded.trim() != "http://www.w3.org/2000/svg" {
                return Err(ChromRenderError::SvgFirewallViolation(format!(
                    "invalid xmlns value '{}' on <{tag_lower}>",
                    val_decoded.trim()
                )));
            }
            continue;
        }

        let val_compact: String = val_decoded
            .chars()
            .filter(|c| !c.is_ascii_control() && !c.is_ascii_whitespace())
            .collect::<String>()
            .to_ascii_lowercase();

        // Block CSS backslash escapes and CSS comments in all CSS-parsed presentation attributes
        if val_decoded.contains('\\') || val_decoded.contains("/*") {
            return Err(ChromRenderError::SvgFirewallViolation(format!(
                "forbidden CSS escape or comment in '{raw_key}' attribute"
            )));
        }

        // Strict static paint allowlist for `fill` and `stroke`
        if matches!(key_lower.as_str(), "fill" | "stroke") {
            validate_static_paint_value(raw_key, &val_decoded)?;
            continue;
        }

        // Restrict `url(...)` values on clip/mask/filter (and block on any other attribute)
        if val_compact.contains("url(") {
            if !matches!(key_lower.as_str(), "clip-path" | "mask" | "filter") {
                return Err(ChromRenderError::SvgFirewallViolation(format!(
                    "url(...) is forbidden in '{raw_key}' attribute"
                )));
            }
            validate_local_url_value(raw_key, &val_decoded)?;
            continue;
        }

        // `clip-path`, `mask`, `filter` may only be `none` or validated `url(#local-id)`
        if matches!(key_lower.as_str(), "clip-path" | "mask" | "filter")
            && !val_decoded.trim().eq_ignore_ascii_case("none")
        {
            return Err(ChromRenderError::SvgFirewallViolation(format!(
                "attribute '{raw_key}' must be 'none' or local url(#id)"
            )));
        }

        // Belt-and-suspenders: block executable/external schemes & CSS functions in any attribute value
        if val_compact.contains("javascript:")
            || val_compact.contains("vbscript:")
            || val_compact.contains("data:")
            || val_compact.contains("http:")
            || val_compact.contains("https:")
            || val_compact.contains("//")
            || val_compact.contains("expression(")
            || val_compact.contains("@import")
        {
            return Err(ChromRenderError::SvgFirewallViolation(format!(
                "forbidden executable or external URI payload in '{raw_key}' attribute"
            )));
        }
    }

    Ok(())
}

/// Strict single-pass XML entity decoder for attribute values.
/// Allows ONLY the 5 predefined XML entities (`&amp;`, `&lt;`, `&gt;`, `&quot;`, `&apos;`)
/// and bounded numeric character references (`&#dec;`, `&#xhex;`).
/// Rejects ALL unknown HTML5/XML named entities (e.g. `&colon;`, `&NewLine;`) and bare `&`.
fn decode_xml_entities_strict(s: &str) -> Result<String, ChromRenderError> {
    if !s.contains('&') {
        return Ok(s.to_string());
    }
    let mut out = String::with_capacity(s.len());
    let mut rest = s;
    while let Some(amp) = rest.find('&') {
        out.push_str(&rest[..amp]);
        let after = &rest[amp + 1..];
        let Some(semi) = after.find(';') else {
            return Err(ChromRenderError::SvgFirewallViolation(
                "unterminated '&' entity reference in SVG attribute".into(),
            ));
        };
        let entity = &after[..semi];
        let ch = match entity {
            "amp" => '&',
            "lt" => '<',
            "gt" => '>',
            "quot" => '"',
            "apos" => '\'',
            _ if entity.starts_with('#') => {
                let num_str = &entity[1..];
                let code = if let Some(hex) = num_str.strip_prefix(['x', 'X']) {
                    if hex.is_empty() || hex.len() > 6 {
                        return Err(ChromRenderError::SvgFirewallViolation(format!(
                            "invalid hex numeric entity '&{entity};'"
                        )));
                    }
                    u32::from_str_radix(hex, 16).ok()
                } else {
                    if num_str.is_empty() || num_str.len() > 7 {
                        return Err(ChromRenderError::SvgFirewallViolation(format!(
                            "invalid decimal numeric entity '&{entity};'"
                        )));
                    }
                    num_str.parse::<u32>().ok()
                };
                let Some(val) = code.filter(|&c| c > 0 && c <= 0x10_FFFF) else {
                    return Err(ChromRenderError::SvgFirewallViolation(format!(
                        "out-of-range numeric entity '&{entity};'"
                    )));
                };
                let Some(decoded_char) = char::from_u32(val) else {
                    return Err(ChromRenderError::SvgFirewallViolation(format!(
                        "invalid Unicode scalar in entity '&{entity};'"
                    )));
                };
                decoded_char
            }
            _ => {
                return Err(ChromRenderError::SvgFirewallViolation(format!(
                    "unknown named entity '&{entity};' forbidden in SVG attribute"
                )));
            }
        };
        out.push(ch);
        rest = &after[semi + 1..];
    }
    out.push_str(rest);
    Ok(out)
}

/// Sanitize and verify an SVG string against the `osi.panel.svg/1` firewall.
pub fn sanitize_svg_firewall(svg: &str) -> Result<String, ChromRenderError> {
    assert_svg_firewall_clean(svg)?;
    Ok(svg.to_string())
}
