use crate::error::ChromRenderError;

/// Verify that an SVG string obeys the strict `osi.panel.svg/1` firewall policy:
/// zero `<script>`, zero `on*=` event attributes, zero `javascript:` URIs,
/// zero `<image>` / `<foreignObject>` / `<iframe>`, and zero external `http(s)://` references.
pub fn assert_svg_firewall_clean(svg: &str) -> Result<(), ChromRenderError> {
    let lower = svg.to_ascii_lowercase();
    let forbidden_tags = [
        "<script",
        "</script",
        "<image",
        "<foreignobject",
        "<iframe",
        "<object",
        "<embed",
        "javascript:",
    ];
    for pat in forbidden_tags {
        if lower.contains(pat) {
            return Err(ChromRenderError::SvgFirewallViolation(format!(
                "forbidden SVG token '{pat}' detected"
            )));
        }
    }

    // Check for inline event handlers `on<alpha>=` inside tags
    let bytes = lower.as_bytes();
    let mut i = 0usize;
    while i + 3 < bytes.len() {
        if (bytes[i] == b' ' || bytes[i] == b'\t' || bytes[i] == b'\n')
            && bytes[i + 1] == b'o'
            && bytes[i + 2] == b'n'
            && bytes[i + 3].is_ascii_alphabetic()
        {
            // Scan forward to see if `=` follows identifier characters
            let mut j = i + 3;
            while j < bytes.len() && bytes[j].is_ascii_alphabetic() {
                j += 1;
            }
            while j < bytes.len() && bytes[j].is_ascii_whitespace() {
                j += 1;
            }
            if j < bytes.len() && bytes[j] == b'=' {
                let handler = &lower[i + 1..j];
                return Err(ChromRenderError::SvgFirewallViolation(format!(
                    "forbidden SVG event handler attribute '{handler}='"
                )));
            }
        }
        i += 1;
    }

    // Block external href/xlink:href URLs
    if lower.contains("href=\"http")
        || lower.contains("href='http")
        || lower.contains("href=\"data:")
        || lower.contains("href='data:")
    {
        return Err(ChromRenderError::SvgFirewallViolation(
            "external or data URI href is forbidden in osi.panel.svg/1".into(),
        ));
    }

    if !lower.contains("<svg") || !lower.contains("</svg>") {
        return Err(ChromRenderError::SvgFirewallViolation(
            "missing root <svg>...</svg> element".into(),
        ));
    }

    Ok(())
}

/// Sanitize and verify an SVG string against the `osi.panel.svg/1` firewall.
pub fn sanitize_svg_firewall(svg: &str) -> Result<String, ChromRenderError> {
    assert_svg_firewall_clean(svg)?;
    Ok(svg.to_string())
}
