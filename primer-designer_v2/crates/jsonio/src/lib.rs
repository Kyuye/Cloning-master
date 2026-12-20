//! Minimal JSON reader and writer, standing in for `serde_json`.
//!
//! The WASM boundary needs a structured format in both directions. Writing it
//! here keeps the dependency count at zero (see the workspace manifest) and
//! means the exact bytes crossing into JavaScript are defined by code in this
//! repository.
//!
//! Object keys are kept in **insertion order**, not sorted, because the
//! snapshot digest in PRD 17.5 is taken over a canonical serialisation: a map
//! that reordered keys between runs would change the digest of an unchanged
//! design. `Value::Object` is therefore a `Vec` of pairs, not a hash map.

#![forbid(unsafe_code)]

use core::fmt::Write as _;

#[derive(Clone, PartialEq, Debug)]
pub enum Value {
    Null,
    Bool(bool),
    /// All numbers are f64, as in JSON itself. Integers are emitted without a
    /// decimal point so that `1.0` serialises as `1`.
    Num(f64),
    Str(String),
    Array(Vec<Value>),
    Object(Vec<(String, Value)>),
}

impl Value {
    pub fn obj() -> Value {
        Value::Object(Vec::new())
    }

    /// Appends a key. Does not check for duplicates: callers build objects
    /// field by field, and a duplicate key would be a programming error that
    /// the round-trip tests catch.
    pub fn set(&mut self, key: &str, value: Value) -> &mut Self {
        if let Value::Object(fields) = self {
            fields.push((key.to_string(), value));
        }
        self
    }

    pub fn push(&mut self, value: Value) -> &mut Self {
        if let Value::Array(items) = self {
            items.push(value);
        }
        self
    }

    pub fn get(&self, key: &str) -> Option<&Value> {
        match self {
            Value::Object(fields) => fields.iter().find(|(k, _)| k == key).map(|(_, v)| v),
            _ => None,
        }
    }

    pub fn as_str(&self) -> Option<&str> {
        match self {
            Value::Str(s) => Some(s),
            _ => None,
        }
    }

    pub fn as_f64(&self) -> Option<f64> {
        match self {
            Value::Num(n) => Some(*n),
            _ => None,
        }
    }

    pub fn as_usize(&self) -> Option<usize> {
        match self {
            Value::Num(n) if *n >= 0.0 && n.fract() == 0.0 => Some(*n as usize),
            _ => None,
        }
    }

    pub fn as_bool(&self) -> Option<bool> {
        match self {
            Value::Bool(b) => Some(*b),
            _ => None,
        }
    }

    pub fn as_array(&self) -> Option<&[Value]> {
        match self {
            Value::Array(items) => Some(items),
            _ => None,
        }
    }

    /// Convenience for reading a string field, returning `""` when absent so
    /// callers can treat missing and empty alike where that is correct.
    pub fn str_or(&self, key: &str, default: &str) -> String {
        self.get(key)
            .and_then(|v| v.as_str())
            .unwrap_or(default)
            .to_string()
    }

    pub fn f64_or(&self, key: &str, default: f64) -> f64 {
        self.get(key).and_then(|v| v.as_f64()).unwrap_or(default)
    }

    pub fn usize_or(&self, key: &str, default: usize) -> usize {
        self.get(key).and_then(|v| v.as_usize()).unwrap_or(default)
    }

    pub fn bool_or(&self, key: &str, default: bool) -> bool {
        self.get(key).and_then(|v| v.as_bool()).unwrap_or(default)
    }

    pub fn to_json(&self) -> String {
        let mut out = String::new();
        self.write(&mut out);
        out
    }

    fn write(&self, out: &mut String) {
        match self {
            Value::Null => out.push_str("null"),
            Value::Bool(true) => out.push_str("true"),
            Value::Bool(false) => out.push_str("false"),
            Value::Num(n) => write_num(*n, out),
            Value::Str(s) => write_string(s, out),
            Value::Array(items) => {
                out.push('[');
                for (i, v) in items.iter().enumerate() {
                    if i > 0 {
                        out.push(',');
                    }
                    v.write(out);
                }
                out.push(']');
            }
            Value::Object(fields) => {
                out.push('{');
                for (i, (k, v)) in fields.iter().enumerate() {
                    if i > 0 {
                        out.push(',');
                    }
                    write_string(k, out);
                    out.push(':');
                    v.write(out);
                }
                out.push('}');
            }
        }
    }
}

/// Non-finite values are not representable in JSON. Emitting `null` keeps the
/// output parseable; callers that care (a Tm that failed to converge, say)
/// should check before serialising rather than relying on this.
fn write_num(n: f64, out: &mut String) {
    if !n.is_finite() {
        out.push_str("null");
    } else if n.fract() == 0.0 && n.abs() < 1e15 {
        let _ = write!(out, "{}", n as i64);
    } else {
        let _ = write!(out, "{}", n);
    }
}

fn write_string(s: &str, out: &mut String) {
    out.push('"');
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            // Control characters must be escaped; U+2028/2029 are escaped too
            // because they terminate lines in JavaScript source contexts.
            c if (c as u32) < 0x20 => {
                let _ = write!(out, "\\u{:04x}", c as u32);
            }
            '\u{2028}' => out.push_str("\\u2028"),
            '\u{2029}' => out.push_str("\\u2029"),
            c => out.push(c),
        }
    }
    out.push('"');
}

pub fn s(text: impl Into<String>) -> Value {
    Value::Str(text.into())
}

pub fn n(x: impl Into<f64>) -> Value {
    Value::Num(x.into())
}

pub fn num_usize(x: usize) -> Value {
    Value::Num(x as f64)
}

pub fn b(x: bool) -> Value {
    Value::Bool(x)
}

pub fn arr(items: Vec<Value>) -> Value {
    Value::Array(items)
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct ParseError {
    pub at: usize,
}

impl core::fmt::Display for ParseError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        write!(f, "malformed JSON at byte {}", self.at)
    }
}

pub fn parse(text: &str) -> Result<Value, ParseError> {
    let bytes = text.as_bytes();
    let mut p = Parser { bytes, pos: 0 };
    p.skip_ws();
    let v = p.value()?;
    p.skip_ws();
    if p.pos != bytes.len() {
        return Err(ParseError { at: p.pos });
    }
    Ok(v)
}

struct Parser<'a> {
    bytes: &'a [u8],
    pos: usize,
}

impl<'a> Parser<'a> {
    fn err<T>(&self) -> Result<T, ParseError> {
        Err(ParseError { at: self.pos })
    }

    fn peek(&self) -> Option<u8> {
        self.bytes.get(self.pos).copied()
    }

    fn skip_ws(&mut self) {
        while matches!(self.peek(), Some(b' ' | b'\t' | b'\n' | b'\r')) {
            self.pos += 1;
        }
    }

    fn expect(&mut self, c: u8) -> Result<(), ParseError> {
        if self.peek() == Some(c) {
            self.pos += 1;
            Ok(())
        } else {
            self.err()
        }
    }

    fn literal(&mut self, word: &str) -> Result<(), ParseError> {
        if self.bytes[self.pos..].starts_with(word.as_bytes()) {
            self.pos += word.len();
            Ok(())
        } else {
            self.err()
        }
    }

    fn value(&mut self) -> Result<Value, ParseError> {
        match self.peek() {
            Some(b'n') => {
                self.literal("null")?;
                Ok(Value::Null)
            }
            Some(b't') => {
                self.literal("true")?;
                Ok(Value::Bool(true))
            }
            Some(b'f') => {
                self.literal("false")?;
                Ok(Value::Bool(false))
            }
            Some(b'"') => Ok(Value::Str(self.string()?)),
            Some(b'[') => self.array(),
            Some(b'{') => self.object(),
            Some(c) if c == b'-' || c.is_ascii_digit() => self.number(),
            _ => self.err(),
        }
    }

    fn array(&mut self) -> Result<Value, ParseError> {
        self.expect(b'[')?;
        let mut items = Vec::new();
        self.skip_ws();
        if self.peek() == Some(b']') {
            self.pos += 1;
            return Ok(Value::Array(items));
        }
        loop {
            self.skip_ws();
            items.push(self.value()?);
            self.skip_ws();
            match self.peek() {
                Some(b',') => self.pos += 1,
                Some(b']') => {
                    self.pos += 1;
                    return Ok(Value::Array(items));
                }
                _ => return self.err(),
            }
        }
    }

    fn object(&mut self) -> Result<Value, ParseError> {
        self.expect(b'{')?;
        let mut fields = Vec::new();
        self.skip_ws();
        if self.peek() == Some(b'}') {
            self.pos += 1;
            return Ok(Value::Object(fields));
        }
        loop {
            self.skip_ws();
            let key = self.string()?;
            self.skip_ws();
            self.expect(b':')?;
            self.skip_ws();
            let val = self.value()?;
            fields.push((key, val));
            self.skip_ws();
            match self.peek() {
                Some(b',') => self.pos += 1,
                Some(b'}') => {
                    self.pos += 1;
                    return Ok(Value::Object(fields));
                }
                _ => return self.err(),
            }
        }
    }

    fn string(&mut self) -> Result<String, ParseError> {
        self.expect(b'"')?;
        let mut out = String::new();
        loop {
            match self.peek() {
                None => return self.err(),
                Some(b'"') => {
                    self.pos += 1;
                    return Ok(out);
                }
                Some(b'\\') => {
                    self.pos += 1;
                    let esc = self.peek().ok_or(ParseError { at: self.pos })?;
                    self.pos += 1;
                    match esc {
                        b'"' => out.push('"'),
                        b'\\' => out.push('\\'),
                        b'/' => out.push('/'),
                        b'b' => out.push('\u{8}'),
                        b'f' => out.push('\u{c}'),
                        b'n' => out.push('\n'),
                        b'r' => out.push('\r'),
                        b't' => out.push('\t'),
                        b'u' => out.push(self.unicode_escape()?),
                        _ => return self.err(),
                    }
                }
                Some(_) => {
                    // Copy one whole UTF-8 scalar so multi-byte characters in
                    // feature names survive the round trip.
                    let rest = core::str::from_utf8(&self.bytes[self.pos..])
                        .map_err(|_| ParseError { at: self.pos })?;
                    let c = rest.chars().next().ok_or(ParseError { at: self.pos })?;
                    self.pos += c.len_utf8();
                    out.push(c);
                }
            }
        }
    }

    fn unicode_escape(&mut self) -> Result<char, ParseError> {
        let hi = self.hex4()?;
        // A high surrogate must be followed by \uDC00-\uDFFF to form a scalar.
        if (0xD800..0xDC00).contains(&hi) {
            if self.peek() == Some(b'\\') {
                self.pos += 1;
                self.expect(b'u')?;
                let lo = self.hex4()?;
                if (0xDC00..0xE000).contains(&lo) {
                    let cp = 0x1_0000 + ((hi - 0xD800) << 10) + (lo - 0xDC00);
                    return char::from_u32(cp).ok_or(ParseError { at: self.pos });
                }
            }
            return self.err();
        }
        char::from_u32(hi).ok_or(ParseError { at: self.pos })
    }

    fn hex4(&mut self) -> Result<u32, ParseError> {
        if self.pos + 4 > self.bytes.len() {
            return self.err();
        }
        let mut v = 0u32;
        for i in 0..4 {
            let d = (self.bytes[self.pos + i] as char)
                .to_digit(16)
                .ok_or(ParseError { at: self.pos + i })?;
            v = v * 16 + d;
        }
        self.pos += 4;
        Ok(v)
    }

    fn number(&mut self) -> Result<Value, ParseError> {
        let start = self.pos;
        if self.peek() == Some(b'-') {
            self.pos += 1;
        }
        while matches!(self.peek(), Some(c) if c.is_ascii_digit()) {
            self.pos += 1;
        }
        if self.peek() == Some(b'.') {
            self.pos += 1;
            while matches!(self.peek(), Some(c) if c.is_ascii_digit()) {
                self.pos += 1;
            }
        }
        if matches!(self.peek(), Some(b'e' | b'E')) {
            self.pos += 1;
            if matches!(self.peek(), Some(b'+' | b'-')) {
                self.pos += 1;
            }
            while matches!(self.peek(), Some(c) if c.is_ascii_digit()) {
                self.pos += 1;
            }
        }
        let text = core::str::from_utf8(&self.bytes[start..self.pos])
            .map_err(|_| ParseError { at: start })?;
        text.parse::<f64>()
            .map(Value::Num)
            .map_err(|_| ParseError { at: start })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn writes_integers_without_a_decimal_point() {
        assert_eq!(n(1.0).to_json(), "1");
        assert_eq!(n(-7.0).to_json(), "-7");
        assert_eq!(num_usize(0).to_json(), "0");
        assert_eq!(n(62.5).to_json(), "62.5");
    }

    /// Non-finite numbers have no JSON form; emitting `null` keeps the document
    /// parseable instead of producing invalid `NaN`.
    #[test]
    fn non_finite_numbers_become_null() {
        assert_eq!(n(f64::NAN).to_json(), "null");
        assert_eq!(n(f64::INFINITY).to_json(), "null");
    }

    #[test]
    fn escapes_strings_safely() {
        assert_eq!(s("a\"b").to_json(), r#""a\"b""#);
        assert_eq!(s("a\\b").to_json(), r#""a\\b""#);
        assert_eq!(s("a\nb\tc").to_json(), r#""a\nb\tc""#);
        assert_eq!(s("\u{1}").to_json(), r#""\u0001""#);
        // U+2028 and U+2029 are valid inside a JSON string but terminate
        // lines in a JavaScript source context, so they are escaped too. The
        // expected text is assembled rather than written as a literal, so an
        // editor normalising this source cannot quietly turn the escape into
        // the raw character and leave the assertion vacuous.
        for ch in ['\u{2028}', '\u{2029}'] {
            let out = s(format!("a{ch}b")).to_json();
            assert!(!out.contains(ch), "{ch:?} was emitted literally");
            assert_eq!(out, format!("\"a{}u{:04x}b\"", '\\', ch as u32));
        }
    }

    /// Key order must be preserved: the frozen-snapshot digest is taken over
    /// this serialisation, so reordering would change the hash of an unchanged
    /// design.
    #[test]
    fn object_key_order_is_insertion_order() {
        let mut v = Value::obj();
        v.set("zebra", n(1)).set("alpha", n(2)).set("middle", n(3));
        assert_eq!(v.to_json(), r#"{"zebra":1,"alpha":2,"middle":3}"#);
    }

    #[test]
    fn round_trips_nested_documents() {
        let src = r#"{"a":[1,2.5,-3],"b":{"c":"x","d":null},"e":true,"f":false,"g":[]}"#;
        let parsed = parse(src).unwrap();
        assert_eq!(parsed.to_json(), src);
    }

    #[test]
    fn reads_fields_with_typed_accessors() {
        let v = parse(r#"{"name":"p1","tm":62.5,"len":20,"ok":true}"#).unwrap();
        assert_eq!(v.str_or("name", ""), "p1");
        assert_eq!(v.f64_or("tm", 0.0), 62.5);
        assert_eq!(v.usize_or("len", 0), 20);
        assert!(v.bool_or("ok", false));
        // Missing keys fall back rather than panicking.
        assert_eq!(v.str_or("absent", "dflt"), "dflt");
        assert_eq!(v.usize_or("tm", 99), 99, "62.5 is not a usize");
    }

    #[test]
    fn parses_unicode_escapes_including_surrogate_pairs() {
        assert_eq!(parse(r#""A""#).unwrap().as_str(), Some("A"));
        assert_eq!(parse(r#""😀""#).unwrap().as_str(), Some("\u{1F600}"));
        // Multi-byte characters pass through unescaped.
        assert_eq!(parse("\"항생제\"").unwrap().as_str(), Some("항생제"));
    }

    #[test]
    fn rejects_malformed_input_instead_of_guessing() {
        for bad in [
            "{", "}", "[1,", "[1,]", "{\"a\"}", "{\"a\":}", "tru", "\"unterminated",
            "{\"a\":1}x", "", "  ", "[1 2]", r#""\q""#, r#""\uD83D""#,
        ] {
            assert!(parse(bad).is_err(), "should reject: {bad:?}");
        }
    }

    #[test]
    fn tolerates_whitespace_everywhere() {
        let v = parse("  {\n \"a\" : [ 1 , 2 ] \t}\n ").unwrap();
        assert_eq!(v.to_json(), r#"{"a":[1,2]}"#);
    }
}
