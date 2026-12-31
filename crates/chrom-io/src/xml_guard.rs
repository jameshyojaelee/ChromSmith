use std::collections::BTreeMap;

use crate::error::ChromIoError;

/// Minimal clean-room XML DOM node parsed with strict nesting depth and DTD/entity rejection.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct XmlNode {
    pub tag: String,
    pub attrs: BTreeMap<String, String>,
    pub text: String,
    pub children: Vec<XmlNode>,
}

impl XmlNode {
    /// Find all direct children matching `tag` (ignoring XML namespace prefixes).
    pub fn children_named<'a>(&'a self, name: &'a str) -> impl Iterator<Item = &'a XmlNode> {
        self.children
            .iter()
            .filter(move |c| strip_ns(&c.tag) == name)
    }

    /// Find the first direct child matching `tag` (ignoring XML namespace prefixes).
    pub fn first_child(&self, name: &str) -> Option<&XmlNode> {
        self.children.iter().find(|c| strip_ns(&c.tag) == name)
    }

    /// Collect all descendant nodes matching `name` recursively.
    pub fn find_all<'a>(&'a self, name: &str, out: &mut Vec<&'a XmlNode>) {
        if strip_ns(&self.tag) == name {
            out.push(self);
        }
        for c in &self.children {
            c.find_all(name, out);
        }
    }

    /// Fetch an attribute value by exact name.
    pub fn attr(&self, key: &str) -> Option<&str> {
        self.attrs.get(key).map(String::as_str)
    }
}

fn strip_ns(tag: &str) -> &str {
    tag.rsplit(':').next().unwrap_or(tag)
}

/// Parse an XML document into an `XmlNode` tree with strict nesting depth and entity bomb protection.
pub fn parse_xml_guarded(xml: &str, max_depth: usize) -> Result<XmlNode, ChromIoError> {
    if xml.contains("<!ENTITY") || xml.contains("<!DOCTYPE") {
        return Err(ChromIoError::InvalidXml(
            "DTD/ENTITY declarations are rejected for security".into(),
        ));
    }

    let bytes = xml.as_bytes();
    let len = bytes.len();
    let mut pos = 0usize;
    let mut stack: Vec<XmlNode> = Vec::new();
    let mut root: Option<XmlNode> = None;

    while pos < len {
        if let Some(rel_lt) = xml[pos..].find('<') {
            let text_chunk = &xml[pos..pos + rel_lt];
            if let Some(top) = stack.last_mut()
                && !text_chunk.is_empty() {
                    top.text.push_str(&unescape_xml(text_chunk));
                }
            pos += rel_lt;
        } else {
            break;
        }

        // Skip processing instructions <?...?>
        if xml[pos..].starts_with("<?") {
            let end = xml[pos + 2..]
                .find("?>")
                .ok_or_else(|| ChromIoError::InvalidXml("unterminated processing instruction".into()))?;
            pos += 2 + end + 2;
            continue;
        }
        // Skip comments <!--...-->
        if xml[pos..].starts_with("<!--") {
            let end = xml[pos + 4..]
                .find("-->")
                .ok_or_else(|| ChromIoError::InvalidXml("unterminated XML comment".into()))?;
            pos += 4 + end + 3;
            continue;
        }
        // CDATA <![CDATA[...]]>
        if xml[pos..].starts_with("<![CDATA[") {
            let end = xml[pos + 9..]
                .find("]]>")
                .ok_or_else(|| ChromIoError::InvalidXml("unterminated CDATA section".into()))?;
            if let Some(top) = stack.last_mut() {
                top.text.push_str(&xml[pos + 9..pos + 9 + end]);
            }
            pos += 9 + end + 3;
            continue;
        }

        // Closing tag </name>
        if xml[pos..].starts_with("</") {
            let end = xml[pos + 2..]
                .find('>')
                .ok_or_else(|| ChromIoError::InvalidXml("unterminated closing tag".into()))?;
            let close_name = xml[pos + 2..pos + 2 + end].trim();
            let node = stack.pop().ok_or_else(|| {
                ChromIoError::InvalidXml(format!("unexpected closing tag </{close_name}>"))
            })?;
            if node.tag != close_name {
                return Err(ChromIoError::InvalidXml(format!(
                    "mismatched closing tag: expected </{}>, got </{close_name}>",
                    node.tag
                )));
            }
            if let Some(parent) = stack.last_mut() {
                parent.children.push(node);
            } else {
                if root.is_some() {
                    return Err(ChromIoError::InvalidXml(
                        "XML document contains multiple root elements".into(),
                    ));
                }
                root = Some(node);
            }
            pos += 2 + end + 1;
            continue;
        }

        // Opening or self-closing tag
        let gt_rel = find_tag_end(&xml[pos + 1..])
            .ok_or_else(|| ChromIoError::InvalidXml("unterminated opening tag".into()))?;
        let raw_inner = &xml[pos + 1..pos + 1 + gt_rel];
        let trimmed = raw_inner.trim();
        let self_closing = trimmed.ends_with('/');
        let tag_body = if self_closing {
            trimmed[..trimmed.len() - 1].trim()
        } else {
            trimmed
        };

        let (tag, attrs) = parse_tag_and_attrs(tag_body)?;
        let node = XmlNode {
            tag,
            attrs,
            text: String::new(),
            children: Vec::new(),
        };

        if self_closing {
            if stack.len() + 1 > max_depth {
                return Err(ChromIoError::XmlDepthExceeded { max_depth });
            }
            if let Some(parent) = stack.last_mut() {
                parent.children.push(node);
            } else {
                if root.is_some() {
                    return Err(ChromIoError::InvalidXml(
                        "XML document contains multiple root elements".into(),
                    ));
                }
                root = Some(node);
            }
        } else {
            if stack.is_empty() && root.is_some() {
                return Err(ChromIoError::InvalidXml(
                    "XML document contains multiple root elements".into(),
                ));
            }
            if stack.len() + 1 > max_depth {
                return Err(ChromIoError::XmlDepthExceeded { max_depth });
            }
            stack.push(node);
        }

        pos += 1 + gt_rel + 1;
    }

    if !stack.is_empty() {
        return Err(ChromIoError::InvalidXml(format!(
            "unclosed XML tag <{}>",
            stack.last().map(|n| n.tag.as_str()).unwrap_or("")
        )));
    }

    root.ok_or_else(|| ChromIoError::InvalidXml("empty XML document".into()))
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

fn parse_tag_and_attrs(body: &str) -> Result<(String, BTreeMap<String, String>), ChromIoError> {
    let mut chars = body.char_indices().peekable();
    let tag_end = body
        .find(|c: char| c.is_whitespace())
        .unwrap_or(body.len());
    let tag = body[..tag_end].to_string();
    if tag.is_empty() {
        return Err(ChromIoError::InvalidXml("empty XML tag name".into()));
    }

    let mut attrs = BTreeMap::new();
    let mut i = tag_end;
    let bytes = body.as_bytes();
    let _ = &mut chars;

    while i < bytes.len() {
        while i < bytes.len() && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        if i >= bytes.len() {
            break;
        }
        let key_start = i;
        while i < bytes.len() && bytes[i] != b'=' && !bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        let key = body[key_start..i].to_string();
        while i < bytes.len() && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        if i >= bytes.len() || bytes[i] != b'=' {
            return Err(ChromIoError::InvalidXml(format!(
                "expected '=' after attribute '{key}'"
            )));
        }
        i += 1;
        while i < bytes.len() && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        if i >= bytes.len() || (bytes[i] != b'"' && bytes[i] != b'\'') {
            return Err(ChromIoError::InvalidXml(format!(
                "expected quoted attribute value for '{key}'"
            )));
        }
        let q = bytes[i];
        i += 1;
        let val_start = i;
        while i < bytes.len() && bytes[i] != q {
            i += 1;
        }
        if i >= bytes.len() {
            return Err(ChromIoError::InvalidXml(format!(
                "unterminated attribute value for '{key}'"
            )));
        }
        let val = unescape_xml(&body[val_start..i]);
        attrs.insert(key, val);
        i += 1;
    }

    Ok((tag, attrs))
}

fn unescape_xml(s: &str) -> String {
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
                    code.and_then(|c| if c == 0 { None } else { char::from_u32(c) })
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
