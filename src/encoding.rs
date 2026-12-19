//! Text encodings. The editor always holds UTF-8; other encodings are converted when a
//! file is opened and converted back when it is saved. UTF-8 files are not converted at
//! all, so large ones stay memory-mapped and stray bytes survive a save.

use encoding_rs::{self as e, EncoderResult};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Encoding {
    codec: &'static e::Encoding,
    /// Starts with a byte-order mark.
    pub bom: bool,
}

/// What the menus offer: (group, encodings).
pub const GROUPS: &[(&str, &[Encoding])] = &[
    ("Unicode", &[Encoding::UTF8, enc(e::UTF_8, true), enc(e::UTF_16LE, true), enc(e::UTF_16BE, true)]),
    (
        "Western and Central European",
        &[Encoding::WINDOWS_1252, enc(e::ISO_8859_15, false), enc(e::MACINTOSH, false), enc(e::WINDOWS_1250, false), enc(e::ISO_8859_2, false), enc(e::WINDOWS_1257, false)],
    ),
    (
        "Cyrillic, Greek and Turkish",
        &[enc(e::WINDOWS_1251, false), enc(e::KOI8_R, false), enc(e::WINDOWS_1253, false), enc(e::WINDOWS_1254, false)],
    ),
    ("Hebrew, Arabic and Vietnamese", &[enc(e::WINDOWS_1255, false), enc(e::WINDOWS_1256, false), enc(e::WINDOWS_1258, false)]),
    (
        "East Asian",
        &[enc(e::SHIFT_JIS, false), enc(e::EUC_JP, false), enc(e::GBK, false), enc(e::GB18030, false), enc(e::BIG5, false), enc(e::EUC_KR, false)],
    ),
];

const fn enc(codec: &'static e::Encoding, bom: bool) -> Encoding {
    Encoding { codec, bom }
}

impl Default for Encoding {
    fn default() -> Self {
        Encoding::UTF8
    }
}

impl Encoding {
    pub const UTF8: Encoding = enc(e::UTF_8, false);
    pub const WINDOWS_1252: Encoding = enc(e::WINDOWS_1252, false);

    pub fn is_utf8(self) -> bool {
        self.codec == e::UTF_8
    }

    fn is_utf16(self) -> bool {
        self.codec == e::UTF_16LE || self.codec == e::UTF_16BE
    }

    pub fn label(self) -> String {
        let n = match self.codec.name() {
            "UTF-16LE" => "UTF-16 LE",
            "UTF-16BE" => "UTF-16 BE",
            "windows-1252" => "Windows-1252 (Latin-1)",
            "windows-1250" => "Windows-1250 (Central European)",
            "windows-1251" => "Windows-1251 (Cyrillic)",
            "windows-1253" => "Windows-1253 (Greek)",
            "windows-1254" => "Windows-1254 (Turkish)",
            "windows-1255" => "Windows-1255 (Hebrew)",
            "windows-1256" => "Windows-1256 (Arabic)",
            "windows-1257" => "Windows-1257 (Baltic)",
            "windows-1258" => "Windows-1258 (Vietnamese)",
            "macintosh" => "Mac Roman",
            "gb18030" => "GB18030",
            n => n,
        };
        match (self.is_utf8(), self.is_utf16(), self.bom) {
            (true, _, true) => format!("{} with BOM", n),
            (_, true, false) => format!("{} without BOM", n),
            _ => n.to_string(),
        }
    }

    /// The offered encoding with this label.
    pub fn from_label(label: &str) -> Option<Encoding> {
        GROUPS.iter().flat_map(|g| g.1).copied().find(|e| e.label() == label)
    }

    /// The encoding of a file that starts with `head` (all of it, or a large part).
    /// Text that is not UTF-8 and has no other sign is taken to be in `fallback`.
    pub fn detect(head: &[u8], fallback: Encoding) -> Encoding {
        if let Some((codec, _)) = e::Encoding::for_bom(head) {
            return enc(codec, true);
        }
        // UTF-16 without a mark: mostly-ASCII text has a zero in every other byte.
        let s = &head[..head.len().min(4096) & !1];
        if s.len() >= 4 {
            let zeros = |from: usize| s.iter().skip(from).step_by(2).filter(|&&b| b == 0).count();
            let (even, odd, half) = (zeros(0), zeros(1), s.len() / 2);
            if odd * 10 >= half * 7 && even * 10 < half {
                return enc(e::UTF_16LE, false);
            }
            if even * 10 >= half * 7 && odd * 10 < half {
                return enc(e::UTF_16BE, false);
            }
        }
        match std::str::from_utf8(head) {
            Err(err) if err.error_len().is_some() => fallback,
            // A character cut off by the end of `head` is not an error.
            _ => Encoding::UTF8,
        }
    }

    /// Length of the byte-order mark for this encoding at the start of `bytes`.
    pub fn bom_len(self, bytes: &[u8]) -> usize {
        match e::Encoding::for_bom(bytes) {
            Some((c, n)) if c == self.codec => n,
            _ => 0,
        }
    }

    /// Converts to UTF-8. True if some bytes were not valid and became '�'.
    pub fn decode(self, bytes: &[u8]) -> (Vec<u8>, bool) {
        let (s, bad) = self.codec.decode_without_bom_handling(&bytes[self.bom_len(bytes)..]);
        (s.into_owned().into_bytes(), bad)
    }

    /// The byte-order mark to write.
    pub fn bom_bytes(self) -> &'static [u8] {
        match (self.bom, self.codec.name()) {
            (true, "UTF-8") => b"\xEF\xBB\xBF",
            (true, "UTF-16LE") => b"\xFF\xFE",
            (true, "UTF-16BE") => b"\xFE\xFF",
            _ => b"",
        }
    }

    /// Converts UTF-8 text to this encoding, without a byte-order mark. Fails rather
    /// than lose a character the encoding does not have.
    pub fn encode(self, text: &[u8]) -> Result<Vec<u8>, String> {
        let line = |at: usize| text[..at].iter().filter(|&&b| b == b'\n').count() + 1;
        let s = std::str::from_utf8(text).map_err(|err| format!("line {} has bytes that are not valid text", line(err.valid_up_to())))?;
        if self.is_utf8() {
            return Ok(text.to_vec());
        }
        if self.is_utf16() {
            let le = self.codec == e::UTF_16LE;
            return Ok(s.encode_utf16().flat_map(|u| if le { u.to_le_bytes() } else { u.to_be_bytes() }).collect());
        }
        let mut encoder = self.codec.new_encoder();
        let mut out = Vec::with_capacity(s.len() + 16);
        let mut pos = 0;
        loop {
            let (r, n) = encoder.encode_from_utf8_to_vec_without_replacement(&s[pos..], &mut out, true);
            pos += n;
            match r {
                EncoderResult::InputEmpty => return Ok(out),
                EncoderResult::OutputFull => out.reserve((s.len() - pos).max(1024)),
                EncoderResult::Unmappable(c) => {
                    return Err(format!("{} has no '{}' (line {}). Choose another encoding, such as UTF-8", self.label(), c, line(pos - c.len_utf8())));
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn detect(b: &[u8]) -> String {
        Encoding::detect(b, Encoding::WINDOWS_1252).label()
    }

    #[test]
    fn detection() {
        assert_eq!(detect(b">a\nACGT\n"), "UTF-8");
        assert_eq!(detect("µ é".as_bytes()), "UTF-8");
        assert_eq!(detect(&"µ".as_bytes()[..1]), "UTF-8"); // cut in the middle
        assert_eq!(detect(b"caf\xE9 au lait"), "Windows-1252 (Latin-1)");
        assert_eq!(detect(b"\xEF\xBB\xBF>a"), "UTF-8 with BOM");
        assert_eq!(detect(b"\xFF\xFE>\0"), "UTF-16 LE");
        assert_eq!(detect(b">\0a\0\n\0A\0"), "UTF-16 LE without BOM");
        assert_eq!(detect(b"\0>\0a\0\n\0A"), "UTF-16 BE without BOM");
        assert_eq!(detect(b""), "UTF-8");
    }

    #[test]
    fn every_offered_encoding_round_trips() {
        for &x in GROUPS.iter().flat_map(|g| g.1) {
            assert_eq!(Encoding::from_label(&x.label()), Some(x));
            let mut file = x.bom_bytes().to_vec();
            file.extend(x.encode(b">a b\r\nACGT\n").unwrap());
            assert_eq!(x.decode(&file), (b">a b\r\nACGT\n".to_vec(), false), "{}", x.label());
        }
        // Every byte value survives in the fallback encoding.
        let all: Vec<u8> = (0..=255).collect();
        let (text, bad) = Encoding::WINDOWS_1252.decode(&all);
        assert!(!bad);
        assert_eq!(Encoding::WINDOWS_1252.encode(&text).unwrap(), all);
    }

    #[test]
    fn unmappable_characters_are_reported() {
        let err = Encoding::WINDOWS_1252.encode("a\nb é\n日本".as_bytes()).unwrap_err();
        assert!(err.contains('日') && err.contains("line 3"), "{}", err);
        assert!(enc(e::UTF_16LE, true).encode(b"a\xFF").is_err());
        assert!(enc(e::UTF_16LE, true).decode(b"\xFF\xFEa\0b").1); // odd length
    }
}
